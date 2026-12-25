"""Gather pipeline: query -> records -> sources (parallel) -> analysis -> exports.

This is the *data-acquisition* flow (``pifbif gather``): it resolves a query
into records, fetches evidence from the source plugins, runs analysis, and
exports. It is NOT the generic chain runner — that is ``pifbif/pipelines.py``
(singular ``pipeline`` here = the one fixed gather flow; plural
``pipelines`` = user-defined plugin chains in ``pipelines/<name>.yaml``).

Ordering constraint: UniProt runs first (it resolves the sequence that the
matches-API sources need); the remaining source plugins then run in parallel
(~5 workers); analysis runs last; every record is saved to cache/records/
and exported to exports/.
"""

from __future__ import annotations

import json
import logging
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from pifbif.config import Config
from pifbif.exports import export_all
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, ProvenanceEntry, Query
from pifbif.plugins import default_registry
from pifbif.plugins.base import PluginContext
from pifbif.plugins.uniprot import (
    apply_entry,
    build_query,
    fetch_cds,
    fetch_references,
    search_uniprot,
)
from pifbif.resolve import (
    NCBI_PROTEIN_RE,
    resolve_ncbi_protein,
    resolve_sequence,
    uniprot_acc_from_fasta_header,
)
from pifbif.runner import PluginRunner

log = logging.getLogger("pifbif.pipeline")

FASTA_SUFFIXES = {".fa", ".fasta", ".faa", ".fas"}


def classify_query(value: str) -> tuple[str, str]:
    """Classify a raw CLI query as accession / gene / organism / file / ncbi_protein.

    All-digit queries are NCBI taxon ids (organism queries, e.g. ``562`` for
    *E. coli*); UniProt accessions always start with a letter, so this never
    shadows an accession. RefSeq protein accessions (NP_/XP_/WP_/YP_/ZP_/AP_)
    are their own type — the identity resolver maps them onto UniProtKB.
    """
    p = Path(value)
    if p.exists() and p.suffix.lower() in FASTA_SUFFIXES:
        return "file", str(p)
    if NCBI_PROTEIN_RE.fullmatch(value):
        return "ncbi_protein", value.upper()
    if re.fullmatch(r"[0-9]{1,7}", value):
        return "organism", value
    if re.fullmatch(r"[A-Z][0-9]{5}", value):
        return "accession", value
    if re.fullmatch(r"[A-Z0-9]{6,12}", value) and any(c.isdigit() for c in value):
        return "accession", value
    return "gene", value


def read_fasta_first(path: str) -> tuple[str, str]:
    """Return (header, sequence) of the first FASTA record."""
    header: str | None = None
    parts: list[str] = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                break
            header = line[1:]
        else:
            parts.append(line.upper())
    return (header or "", "".join(parts))


class Pipeline:
    def __init__(self, config: Config, registry=None):
        self.config = config
        self.registry = registry or default_registry(config)
        self.http = HttpClient(config)
        self.runner = PluginRunner(config, self.http)

    # -- selection -----------------------------------------------------------

    def _select(self, plugins: list[str] | None, exclude: list[str] | None) -> set[str]:
        names = set(self.registry.names())
        if plugins:
            selected = {p for p in plugins if p in names}
            unknown = set(plugins) - names
            if unknown:
                log.warning("unknown plugins requested: %s", sorted(unknown))
        else:
            # Default: only plugins marked default=True run; optional plugins
            # (default=False) are opt-in via --plugins.
            selected = {p.name for p in self.registry.list() if p.default}
        for name in exclude or []:
            selected.discard(name)
        return selected

    # -- record helpers ---------------------------------------------------------

    def _new_record(self, q: Query, index: int) -> ProteinRecord:
        if q.type in ("accession", "ncbi_protein"):
            rid = q.value
        else:
            base = f"{q.value}_{q.organism or 'unknown'}"
            rid = base if index == 0 else f"{base}_{index}"
            if q.type == "file":
                # An absolute FASTA path would escape cache/ and exports/ via
                # pathlib's absolute-join semantics (base / "/abs/x" == "/abs/x");
                # slug it into a safe, deterministic record id instead.
                rid = re.sub(r"[^A-Za-z0-9._-]+", "_", rid).strip("_") or "file_input"
        return ProteinRecord(record_id=rid, query=q)

    def _save_record(self, record: ProteinRecord) -> Path:
        d = self.config.cache_dir / "records" / record.record_id
        d.mkdir(parents=True, exist_ok=True)
        path = d / "record.json"
        path.write_text(record.to_json())
        return path

    def _save_raw(self, record: ProteinRecord, source: str, raw: Any) -> None:
        d = self.config.cache_dir / "records" / record.record_id / "raw"
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{source}.json").write_text(json.dumps(raw, indent=2))

    def _write_batch_manifest(self, q: Query, records: list[ProteinRecord]) -> str:
        """Write ``cache/records/batches/<batch_id>.json``; return the batch id.

        A batch is a multi-record query result (e.g. an organism scan). The
        manifest lets ``pifbif run <batch-pipeline> <batch_id>`` address the
        whole record set.
        """
        stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
        slug = re.sub(r"[^A-Za-z0-9]+", "_", q.value).strip("_") or "query"
        batch_id = f"batch_{stamp}_{slug}"
        d = self.config.cache_dir / "records" / "batches"
        d.mkdir(parents=True, exist_ok=True)
        manifest = {
            "batch_id": batch_id,
            "query": q.value,
            "query_type": q.type,
            "organism": q.organism,
            "created_at": HttpClient.now().isoformat(),
            "record_ids": [r.record_id for r in records],
        }
        (d / f"{batch_id}.json").write_text(json.dumps(manifest, indent=2))
        return batch_id

    # -- gather -----------------------------------------------------------------

    def gather(
        self,
        query: str,
        organism: str | None = None,
        limit: int = 3,
        plugins: list[str] | None = None,
        exclude: list[str] | None = None,
        formats: tuple[str, ...] = ("json", "md", "fasta", "csv"),
    ) -> tuple[list[ProteinRecord], str | None]:
        """Resolve a query into records; return ``(records, batch_id)``.

        ``batch_id`` is set when the query resolves to more than one record
        (a batch manifest is written to ``cache/records/batches/``).
        """
        # Bulk annotation path: never provision conda envs mid-gather (heavy
        # predictors are skipped + recorded when their env is missing, as
        # before run-time auto-create existed). Provision explicitly with
        # `pifbif plugins install <name>` or a single `pifbif run <plugin>`.
        self.runner.auto_create_env = False
        qtype, qvalue = classify_query(query)
        q = Query(type=qtype, value=qvalue, organism=organism)
        selected = self._select(plugins, exclude)
        records: list[ProteinRecord] = []

        # --- anchor: UniProt (or file input) --------------------------------
        uniprot_on = "uniprot" in selected and self.config.sources.uniprot.enabled
        uniparc_on = uniprot_on and self.config.sources.uniparc.enabled
        if qtype == "file":
            header, seq = read_fasta_first(qvalue)
            rec = self._new_record(q, 0)
            rec.set_sequence(seq, "file")
            if header:
                rec.gene.primary = header.split()[0]
                rec.protein_name = " ".join(header.split()[1:]) or None
            anchored = False
            header_acc = uniprot_acc_from_fasta_header(header)
            if uniprot_on and header_acc:
                # the header declares a UniProt accession (sp|P68871|...):
                # the most direct identity signal; UniParc is the fallback
                anchored = self._anchor_by_accession(rec, header_acc, "fasta_header")
            if not anchored and uniparc_on and rec.sequence.length:
                anchored = self._uniparc_file_fallback(rec)
            if not anchored:
                rec.add_provenance(
                    ProvenanceEntry(
                        source="uniprot",
                        status="skipped",
                        error=(
                            "file input; UniProt search not used"
                            if not uniparc_on
                            else "file input; no UniProtKB identity via UniParc"
                        ),
                        fetched_at=HttpClient.now(),
                    )
                )
            records.append(rec)
        elif qtype == "ncbi_protein" and uniprot_on:
            records.append(self._gather_ncbi_protein(q))
        elif uniprot_on:
            seed = self._new_record(q, 0)
            ctx = PluginContext(self.config, self.http, record=seed)
            try:
                # Fetch up to `limit` candidates so `--limit N` is not
                # capped by the configured search_size (default 5).
                entries = search_uniprot(ctx, build_query(seed),
                                         size=limit if limit > 0 else None)
            except Exception as exc:
                seed.add_provenance(
                    ProvenanceEntry(
                        source="uniprot", status="error", error=str(exc), fetched_at=HttpClient.now()
                    )
                )
                self._save_record(seed)
                return [seed], None
            if not entries:
                seed.add_provenance(
                    ProvenanceEntry(
                        source="uniprot",
                        status="error",
                        error=f"no UniProt entry for query {q.value!r}",
                        fetched_at=HttpClient.now(),
                    )
                )
                self._save_record(seed)
                return [seed], None
            n = limit if limit > 0 else len(entries)
            query_str = build_query(seed)
            for i, entry in enumerate(entries[:n]):
                rec = self._new_record(q, i)
                ctx = PluginContext(self.config, self.http, record=rec)
                self._anchor_entry(rec, entry, ctx, query_str=query_str)
                records.append(rec)
        else:
            rec = self._new_record(q, 0)
            rec.add_provenance(
                ProvenanceEntry(
                    source="uniprot",
                    status="skipped",
                    error="excluded or disabled",
                    fetched_at=HttpClient.now(),
                )
            )
            records.append(rec)

        # --- remaining source plugins, in parallel ---------------------------
        source_plugins = [
            p
            for p in self.registry.list()
            if p.kind.value == "source" and p.name in selected and p.name != "uniprot"
        ]
        for rec in records:
            ctx = PluginContext(self.config, self.http, record=rec)
            if not source_plugins:
                continue
            with ThreadPoolExecutor(max_workers=min(5, len(source_plugins))) as pool:
                futures = {pool.submit(self.runner.run, p, rec, ctx): p for p in source_plugins}
                for fut in as_completed(futures):
                    plugin = futures[fut]
                    result = fut.result()
                    log.info("  [%s] %s: %s", rec.record_id, plugin.name, result.status)
                    if result.raw:
                        self._save_raw(rec, plugin.name, result.raw)

        # --- heavy predictors (GPU; skipped + recorded if env/GPU unavailable) ---
        heavy_plugins = [
            p for p in self.registry.list() if p.kind.value == "heavy" and p.name in selected
        ]
        for rec in records:
            for p in heavy_plugins:
                ctx = PluginContext(self.config, self.http, record=rec)
                result = self.runner.run(p, rec, ctx)
                log.info("  [%s] %s: %s", rec.record_id, p.name, result.status)

        # --- analysis (light + CPU predictors); the light 'analysis' runs last ---
        analysis_plugins = [
            p for p in self.registry.list() if p.kind.value == "analysis" and p.name in selected
        ]
        analysis_plugins.sort(key=lambda p: (p.name == "analysis", p.name))
        for rec in records:
            for p in analysis_plugins:
                ctx = PluginContext(self.config, self.http, record=rec)
                self.runner.run(p, rec, ctx)

        # --- batch manifest (multi-record queries) ------------------------------
        # A query that resolves to >1 record is a *batch*: the manifest lets
        # `pifbif run <batch-pipeline> <batch_id>` address the whole set.
        batch_id: str | None = None
        if len(records) > 1:
            batch_id = self._write_batch_manifest(q, records)
            log.info("batch %s: %d records", batch_id, len(records))

        # --- save + export ------------------------------------------------------
        for rec in records:
            self._save_record(rec)
            out_dir = self.config.exports_dir / rec.record_id
            try:
                paths = export_all(rec, formats, out_dir)
                log.info("exported %s -> %s", rec.record_id, ", ".join(p.name for p in paths))
            except Exception as exc:
                log.error("export failed for %s: %s", rec.record_id, exc)
        return records, batch_id

    # -- identity-resolution helpers ------------------------------------------

    def _anchor_entry(
        self,
        rec: ProteinRecord,
        entry: dict[str, Any],
        ctx: PluginContext,
        query_str: str,
        resolution: str | None = None,
    ) -> None:
        """Apply one UniProt search entry to ``rec`` (identity, annotations,
        literature, CDS) and record the anchor provenance."""
        apply_entry(rec, entry, ctx)
        rec.references = fetch_references(entry, ctx)
        note = fetch_cds(rec, ctx)
        if rec.accessions.uniprot:
            rec.record_id = rec.accessions.uniprot
        rec.add_provenance(
            ProvenanceEntry(
                source="uniprot",
                status="ok",
                version="0.1.0",
                url=f"{self.config.sources.uniprot.base_url}/uniprotkb/search",
                fetched_at=HttpClient.now(),
                error=note,
            )
        )
        if resolution:
            rec.flags["identity_resolution"] = resolution
        self._save_raw(rec, "uniprot", {"query": query_str, "entry": entry})

    def _anchor_by_accession(
        self, rec: ProteinRecord, acc: str, resolution: str
    ) -> bool:
        """Search UniProtKB for ``acc`` and anchor ``rec`` on the hit.

        Returns True when the record was anchored; failures record an error
        provenance entry and leave the record unanchored.
        """
        ctx = PluginContext(self.config, self.http, record=rec)
        query_str = f"accession:{acc}"
        try:
            entries = search_uniprot(ctx, query_str, size=1)
        except Exception as exc:
            rec.add_provenance(
                ProvenanceEntry(
                    source="uniprot", status="error",
                    error=f"search failed for {acc}: {exc}",
                    fetched_at=HttpClient.now(),
                )
            )
            return False
        if not entries:
            rec.add_provenance(
                ProvenanceEntry(
                    source="uniprot", status="error",
                    error=f"no UniProtKB entry for {acc}",
                    fetched_at=HttpClient.now(),
                )
            )
            return False
        self._anchor_entry(rec, entries[0], ctx, query_str=query_str, resolution=resolution)
        return True

    def _uniparc_file_fallback(self, rec: ProteinRecord) -> bool:
        """FASTA identity fallback: sequence md5 -> UniParc -> UniProtKB.

        Anchors ``rec`` from the resolved accession when UniParc knows a
        UniProtKB entry for the exact sequence; otherwise records the UniParc
        metadata on the record. Returns True when the record was anchored.
        """
        ctx = PluginContext(self.config, self.http, record=rec)
        try:
            res = resolve_sequence(ctx, rec.sequence.md5)
        except Exception as exc:
            rec.add_provenance(
                ProvenanceEntry(
                    source="uniparc", status="error",
                    error=f"checksum search failed: {exc}", fetched_at=HttpClient.now(),
                )
            )
            rec.flags["identity_resolution"] = "none"
            return False
        if res.uniparc_id:
            rec.accessions.other["uniparc"] = res.uniparc_id
            rec.add_provenance(
                ProvenanceEntry(
                    source="uniparc", status="ok",
                    url=(
                        f"{self.config.sources.uniparc.base_url}"
                        f"/uniparc/search?query=checksum:{rec.sequence.md5}"
                    ),
                    fetched_at=HttpClient.now(),
                )
            )
        if not res.uniprot:
            rec.flags["identity_resolution"] = "uniparc_only" if res.uniparc_id else "none"
            return False
        return self._anchor_by_accession(rec, res.uniprot, "uniparc_checksum")

    def _gather_ncbi_protein(self, q: Query) -> ProteinRecord:
        """Resolve an NCBI RefSeq protein accession and anchor (or degrade).

        Resolved -> one record anchored on the UniProtKB accession (the
        original NCBI accession is kept in ``accessions.refseq`` and
        ``accessions.other["ncbi_query"]``). Unresolved -> a degraded record
        that keeps the NCBI-fetched sequence (tier ``ncbi``) plus any UniParc
        metadata; UniProt-keyed sources skip cleanly and sequence-keyed ones
        still run.
        """
        rec = self._new_record(q, 0)
        rec.accessions.refseq = q.value
        rec.accessions.other["ncbi_query"] = q.value
        ctx = PluginContext(self.config, self.http, record=rec)
        try:
            res = resolve_ncbi_protein(ctx, q.value)
        except Exception as exc:
            rec.add_provenance(
                ProvenanceEntry(
                    source="uniprot", status="error",
                    error=f"identity resolution failed: {exc}", fetched_at=HttpClient.now(),
                )
            )
            rec.flags["identity_resolution"] = "none"
            return rec
        if res.sequence and not rec.sequence.seq:
            rec.set_sequence(res.sequence, "ncbi")
        if res.organism and not rec.organism.scientific_name:
            rec.organism.scientific_name = res.organism
        if res.uniparc_id:
            rec.accessions.other["uniparc"] = res.uniparc_id
            rec.add_provenance(
                ProvenanceEntry(
                    source="uniparc", status="ok",
                    url=f"{self.config.sources.uniparc.base_url}/uniparc/search",
                    fetched_at=HttpClient.now(),
                )
            )
        if res.uniprot:
            self._anchor_by_accession(
                rec, res.uniprot, res.method or "identity_resolution"
            )
            return rec
        rec.flags["identity_resolution"] = "uniparc_only" if res.uniparc_id else "none"
        rec.add_provenance(
            ProvenanceEntry(
                source="uniprot", status="error",
                error=f"no UniProtKB entry for {q.value} ({res.note or 'unresolved'})",
                fetched_at=HttpClient.now(),
            )
        )
        return rec
