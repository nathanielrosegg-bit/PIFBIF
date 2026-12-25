"""UniProt source plugin (anchor source, toggleable).

Live API reality (re-verified 2026-12): ``rest.uniprot.org/uniprotkb/entries/<acc>``
is 404 and the idmapping API is dead (``/idmapping/stream`` -> 404; async
run/status/results jobs never complete) — the only working REST surface is
``/uniprotkb/search`` with a fixed field vocabulary. The search response
carries NO ``reviewed``/``ec``/``go`` keys: review status is ``entryType``
("UniProtKB reviewed (Swiss-Prot)" / "... unreviewed (TrEMBL)"), EC numbers
live under ``proteinDescription...ecNumbers``, GO annotations under
``uniProtKBCrossReferences`` (database=="GO", GoTerm "P:xxx"/"C:xxx"/"F:xxx"),
comment texts use the ``value`` key, and feature types are title case
("Domain", "Natural variant"). ``apply_entry`` reads both the live and the
legacy shapes so cached fixtures keep working. This plugin builds the search
query from the record's query type, applies the top hit(s) to the record,
pulls PubMed metadata for cited PMIDs, and does a best-effort CDS lookup via
NCBI RefSeq.
"""

from __future__ import annotations

from typing import Any

from pifbif.models import (
    Disease,
    Domain,
    FunctionAnnotation,
    Ptm,
    Reference,
    SubcellularLocation,
    Topology,
    Variant,
)
from pifbif.ncbi import NcbiClient
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult

# Verified-valid search API fields (2026-09 probe).
SEARCH_FIELDS = [
    "accession",
    "id",
    "protein_name",
    "sequence",
    "reviewed",
    "length",
    "organism_id",
    "organism_name",
    "gene_names",
    "ec",
    "go",
    "go_f",
    "go_c",
    "go_p",
    "cc_function",
    "cc_subcellular_location",
    "cc_ptm",
    "cc_disease",
    "cc_cofactor",
    "cc_domain",
    "cc_interaction",
    "cc_sequence_caution",
    "ft_domain",
    "ft_variant",
    "ft_region",
    "ft_motif",
    "ft_repeat",
    "ft_dna_bind",
    "ft_conflict",
    "ft_lipid",
    "ft_strand",
    # topology + PTM features (verified requestable 2026-12; the fields=
    # allowlist silently filters features, so omitting these dropped the
    # Transmembrane/Topological-domain/Modified-residue/Glycosylation data)
    "ft_transmem",
    "ft_topo_dom",
    "ft_intramem",
    "ft_mod_res",
    "ft_carbohyd",
]


def build_query(record) -> str:
    """Translate the record's query into a UniProt search query."""
    q = record.query
    if q.type == "accession":
        return f"accession:{q.value}"
    if q.type == "gene":
        parts = [f"gene_exact:{q.value}"]
        if q.organism:
            if q.organism.strip().isdigit():
                parts.append(f"organism_id:{q.organism.strip()}")
            else:
                parts.append(f'organism_name:"{q.organism.strip()}"')
        return " AND ".join(parts)
    if q.type == "organism":
        return f"organism_id:{q.value}" if q.value.strip().isdigit() else f'organism_name:"{q.value}"'
    raise ValueError(f"cannot build UniProt query for type {q.type!r}")


def search_uniprot(ctx: PluginContext, query: str,
                   size: int | None = None) -> list[dict[str, Any]]:
    """Run the UniProt search API; return the list of entry dicts.

    ``size`` overrides the configured search size; ``gather`` passes the
    requested ``--limit`` so organism queries can yield N candidates.
    The search endpoint caps ``size`` at 500 per request, so larger
    limits are fetched by cursor pagination (``Link: <...>; rel="next"``).
    """
    cfg = ctx.config.sources.uniprot
    url = f"{cfg.base_url}/uniprotkb/search"
    wanted = size if size and size > 0 else cfg.search_size
    params = {
        "query": query,
        "format": "json",
        "size": min(wanted, 500),
        "fields": ",".join(SEARCH_FIELDS),
    }
    payload, link = ctx.http.get_json_linked(url, params=params)
    results: list[dict[str, Any]] = list(payload.get("results", []))
    if len(results) < wanted and not link and results:
        # Stale cache entry written before link caching (or a stripped
        # Link header): refetch page 1 once, bypassing the cache.
        payload, link = ctx.http.get_json_linked(url, params=params, force=True)
        results = list(payload.get("results", []))
    while link and len(results) < wanted:
        payload, link = ctx.http.get_json_linked(link)
        results.extend(payload.get("results", []))
    return results[:wanted]


def collect_pmids(entry: dict[str, Any]) -> list[str]:
    """Walk the entry for evidence dicts with source == 'PubMed'."""
    pmids: list[str] = []

    def walk(node: Any) -> None:
        if isinstance(node, dict):
            if node.get("source") == "PubMed" and node.get("id"):
                pmids.append(str(node["id"]))
            for value in node.values():
                walk(value)
        elif isinstance(node, list):
            for item in node:
                walk(item)

    walk(entry)
    # de-duplicate, preserve order
    seen: set[str] = set()
    out = []
    for pmid in pmids:
        if pmid not in seen:
            seen.add(pmid)
            out.append(pmid)
    return out


# GoTerm prefix -> FunctionAnnotation category (same convention as QuickGO's
# goAspect mapping in plugins/quickgo.py).
GO_CATEGORY = {"P": "BP", "F": "MF", "C": "CC"}


def _is_reviewed(entry: dict[str, Any]) -> bool:
    """Review status from the live shape (``entryType``), with a fallback for
    the legacy ``reviewed`` boolean carried by older cached fixtures."""
    entry_type = str(entry.get("entryType") or "")
    if entry_type:
        return "uniprotkb reviewed" in entry_type.lower()
    return bool(entry.get("reviewed"))


def _first_ec(entry: dict[str, Any]) -> str | None:
    """EC number: legacy top-level ``ec`` list, else the live
    ``proteinDescription...ecNumbers`` values (recommended, then alternative).
    """
    legacy = entry.get("ec") or []
    if legacy:
        return str(legacy[0])
    desc = entry.get("proteinDescription") or {}
    recommended = desc.get("recommendedName") or {}
    for ecn in recommended.get("ecNumbers") or []:
        if ecn.get("value"):
            return str(ecn["value"])
    for alt in desc.get("alternativeNames") or []:
        for ecn in alt.get("ecNumbers") or []:
            if ecn.get("value"):
                return str(ecn["value"])
    return None


def _go_from_xrefs(entry: dict[str, Any]) -> list[tuple[str, str | None, str | None]]:
    """``(go_id, term, category)`` triples from ``uniProtKBCrossReferences``.

    The live search API never returns a top-level ``go`` list; GO annotations
    are cross-references whose GoTerm property looks like ``"C:centrosome"``
    (prefix P/C/F -> category BP/CC/MF).
    """
    out: list[tuple[str, str | None, str | None]] = []
    for xref in entry.get("uniProtKBCrossReferences") or []:
        if xref.get("database") != "GO" or not xref.get("id"):
            continue
        term: str | None = None
        category: str | None = None
        for prop in xref.get("properties") or []:
            if prop.get("key") != "GoTerm":
                continue
            raw = str(prop.get("value") or "")
            prefix, sep, name = raw.partition(":")
            if sep:
                category = GO_CATEGORY.get(prefix.strip().upper())
                term = name.strip() or None
            else:
                term = raw or None
        out.append((str(xref["id"]), term, category))
    return out


# UniProt feature type -> Topology.kind
TOPOLOGY_KIND = {
    "TRANSMEMBRANE": "transmembrane",
    "TOPOLOGICAL DOMAIN": "topological_domain",
    "INTRAMEMBRANE": "intramembrane",
}

# Feature/comment types that carry per-residue PTM information
PTM_FEATURE_TYPES = ("MODIFIED RESIDUE", "GLYCOSYLATION")


def _side(description: str | None) -> str | None:
    """Normalize a topological-domain description ("Extracellular",
    "Cytoplasmic", ...) to a machine-readable side label."""
    d = (description or "").lower()
    if "extracellular" in d:
        return "extracellular"
    if "cytoplas" in d or "cytosol" in d:
        return "cytoplasmic"
    if "lumen" in d:
        return "lumen"
    if "periplas" in d:
        return "periplasmic"
    return None


def _evidence_pmids(obj: dict[str, Any]) -> list[str]:
    """PubMed citation ids from a feature/text ``evidences`` list.

    Non-PubMed evidence (e.g. ECO:0000250 sequence similarity -> another
    UniProtKB entry) is prediction provenance, not a citation, and is skipped.
    """
    out: list[str] = []
    for ev in obj.get("evidences") or []:
        if ev.get("source") == "PubMed" and ev.get("id"):
            pmid = str(ev["id"])
            if pmid not in out:
                out.append(pmid)
    return out


def _evidence_labels(obj: dict[str, Any]) -> list[str]:
    """Human-readable provenance for non-citation evidence (ECO codes and
    their targets, e.g. ``ECO:0000250:UniProtKB:O48814``)."""
    out: list[str] = []
    for ev in obj.get("evidences") or []:
        code = ev.get("evidenceCode") or ""
        src = ev.get("source")
        idv = ev.get("id")
        parts = [p for p in (code, src, idv) if p]
        if parts:
            label = ":".join(str(p) for p in parts)
            if label not in out:
                out.append(label)
    return out


def apply_entry(record, entry: dict[str, Any], ctx: PluginContext) -> None:
    """Fill the record from one UniProt search entry."""
    now = ctx.http.now()
    reviewed = _is_reviewed(entry)

    record.accessions.uniprot = entry.get("primaryAccession") or record.accessions.uniprot
    record.accessions.other["uniprot_id"] = str(entry.get("uniProtkbId", ""))
    if entry.get("extraAttributes", {}).get("uniParcId"):
        record.accessions.other["uniparc"] = str(entry["extraAttributes"]["uniParcId"])

    # gene
    genes = entry.get("genes") or []
    if genes:
        record.gene.primary = (genes[0].get("geneName") or {}).get("value") or record.gene.primary
        synonyms: list[str] = []
        for g in genes:
            for syn in g.get("synonyms") or []:
                name = syn.get("value")
                if name and name not in synonyms:
                    synonyms.append(name)
        record.gene.synonyms = synonyms

    # organism
    org = entry.get("organism") or {}
    record.organism = type(record.organism)(
        taxon_id=org.get("taxonId"),
        scientific_name=org.get("scientificName"),
        common_name=org.get("commonName"),
    )

    # protein name
    desc = entry.get("proteinDescription") or {}
    rec_name = (desc.get("recommendedName") or {}).get("fullName") or {}
    record.protein_name = rec_name.get("value") or record.protein_name

    # sequence
    seq = (entry.get("sequence") or {}).get("value") or ""
    if seq:
        record.set_sequence(seq, "uniprot_reviewed" if reviewed else "uniprot_unreviewed")

    # EC (live shape: proteinDescription...ecNumbers; legacy: top-level "ec")
    ec_value = _first_ec(entry)
    if ec_value:
        record.enzyme.ec = ec_value

    # GO annotations: legacy top-level "go" list first, then the live
    # uniProtKBCrossReferences (database=="GO"); de-duplicated by go_id.
    seen_go: set[str] = set()
    for go in entry.get("go") or []:
        go_id = str(go["id"]) if go.get("id") else None
        if go_id:
            seen_go.add(go_id)
        record.function.append(
            FunctionAnnotation(
                go_id=go_id,
                term=go.get("term"),
                category=go.get("category"),
                source="uniprot",
                fetched_at=now,
            )
        )
    for go_id, term, category in _go_from_xrefs(entry):
        if go_id in seen_go:
            continue
        seen_go.add(go_id)
        record.function.append(
            FunctionAnnotation(
                go_id=go_id,
                term=term,
                category=category,
                source="uniprot",
                fetched_at=now,
            )
        )

    # comments
    for comment in entry.get("comments") or []:
        ctype = comment.get("commentType")
        # live shape uses "value"; legacy/cached fixtures used "text"
        texts = [
            t.get("value") or t.get("text")
            for t in comment.get("texts") or []
            if t.get("value") or t.get("text")
        ]
        if ctype == "FUNCTION":
            for text in texts:
                record.function.append(
                    FunctionAnnotation(term=text, category="function", source="uniprot", fetched_at=now)
                )
        elif ctype == "SUBCELLULAR LOCATION":
            for text in texts:
                record.subcellular_location.append(
                    SubcellularLocation(location=text, source="uniprot", fetched_at=now)
                )
        elif ctype == "PTM":
            # iterate the text objects (not the pre-extracted strings) so each
            # PTM keeps its evidence PMIDs as citations
            for tobj in comment.get("texts") or []:
                text = tobj.get("value") or tobj.get("text")
                if not text:
                    continue
                record.ptms.append(
                    Ptm(
                        type="ptm",
                        description=text,
                        pmids=_evidence_pmids(tobj),
                        evidence=_evidence_labels(tobj),
                        source="uniprot",
                        fetched_at=now,
                    )
                )
        elif ctype == "DISEASE":
            # live shape carries a structured "disease" object and NO top-level
            # texts (note.texts is boilerplate); legacy fixtures used texts only
            dis = comment.get("disease") or {}
            name = dis.get("diseaseId") or (texts[0] if texts else None)
            if name:
                record.disease.append(
                    Disease(
                        id=dis.get("diseaseAccession"),
                        name=name,
                        description=dis.get("description"),
                        source="uniprot",
                        fetched_at=now,
                    )
                )

    # features (live API types are title case: "Domain", "Natural variant";
    # match case-insensitively so legacy fixtures keep working too)
    for feature in entry.get("features") or []:
        ftype = str(feature.get("type") or "")
        fkey = ftype.upper()
        loc = feature.get("location") or {}
        start = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        desc_text = feature.get("description")
        if fkey == "DOMAIN":
            label = desc_text or ftype or "domain"
            record.domains.append(
                Domain(
                    id=label,
                    name=label,
                    start=start,
                    end=end,
                    method="uniprot_curated",
                    database="uniprot",
                    source="uniprot",
                    fetched_at=now,
                )
            )
        elif fkey in ("NATURAL VARIANT", "VARIANT"):
            record.variants.append(
                Variant(
                    position=str(start) if start is not None else None,
                    type=ftype or "variant",
                    description=desc_text,
                    source="uniprot",
                    fetched_at=now,
                )
            )
        elif fkey in TOPOLOGY_KIND:
            record.topology.append(
                Topology(
                    start=start,
                    end=end,
                    kind=TOPOLOGY_KIND[fkey],
                    side=_side(desc_text),
                    description=desc_text,
                    source="uniprot",
                    fetched_at=now,
                )
            )
        elif fkey in PTM_FEATURE_TYPES:
            record.ptms.append(
                Ptm(
                    type=ftype.lower(),
                    description=desc_text,
                    position=str(start) if start is not None else None,
                    pmids=_evidence_pmids(feature),
                    evidence=_evidence_labels(feature),
                    source="uniprot",
                    fetched_at=now,
                )
            )

    # standard localization = curated subcellular location (first entry)
    if record.subcellular_location and not record.localization.standard:
        record.localization.standard = record.subcellular_location[0].location


def fetch_references(entry: dict[str, Any], ctx: PluginContext) -> list[Reference]:
    """PubMed metadata for PMIDs cited in the entry (capped)."""
    cfg = ctx.config.sources.uniprot
    pmids = collect_pmids(entry)
    if not pmids:
        return []
    cap = cfg.max_references if cfg.max_references > 0 else len(pmids)
    pmids = pmids[:cap]
    try:
        ncbi = NcbiClient(ctx.config)
        meta = ncbi.pubmed_metadata(pmids)
    except Exception as exc:  # references are best-effort
        ctx.log.warning("pubmed metadata failed: %s", exc)
        return []
    now = ctx.http.now()
    refs = []
    for m in meta:
        refs.append(
            Reference(
                pmid=m.get("pmid"),
                doi=m.get("doi"),
                title=m.get("title"),
                authors=m.get("authors") or [],
                year=m.get("year"),
                journal=m.get("journal"),
                source="pubmed",
                fetched_at=now,
            )
        )
    return refs


def fetch_cds(record, ctx: PluginContext) -> str | None:
    """Best-effort CDS via NCBI RefSeq; returns a provenance note."""
    gene = record.gene.primary
    org = record.organism.scientific_name
    if not gene or not org:
        return None
    try:
        ncbi = NcbiClient(ctx.config)
        cds, source = ncbi.fetch_cds(gene, org)
    except Exception as exc:
        ctx.log.warning("CDS lookup failed: %s", exc)
        return f"cds_lookup_failed: {exc}"
    if cds:
        record.set_dna(cds, source)
        return None
    return "cds_not_found: no RefSeq mRNA CDS resolved"


class UniProtPlugin(BasePlugin):
    """Anchor source: resolves identity, sequence, and curated annotations."""

    name = "uniprot"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.uniprot"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return ctx.config.sources.uniprot.enabled

    def run(self, record, ctx: PluginContext) -> PluginResult:
        query = build_query(record)
        entries = search_uniprot(ctx, query)
        if not entries:
            return PluginResult(status="error", error=f"no UniProt entry for query {query!r}")

        apply_entry(record, entries[0], ctx)
        record.references = fetch_references(entries[0], ctx)
        note = fetch_cds(record, ctx)

        data = {
            "uniprot": record.accessions.uniprot,
            "candidates": [e.get("primaryAccession") for e in entries],
        }
        if note:
            data["note"] = note
        return PluginResult(
            status="ok",
            data=data,
            raw={"query": query, "entry": entries[0], "n_candidates": len(entries)},
        )
