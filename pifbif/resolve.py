"""Identity resolution: NCBI protein accessions and bare sequences -> UniProtKB.

The UniProt anchor is the spine of a gather (13 of 20 sources key off the
UniProt accession), but plenty of real inputs are not UniProt accessions:
NCBI RefSeq protein accessions (NP_/XP_/WP_/YP_/ZP_/AP_) and raw FASTA
sequences. This module resolves those onto UniProtKB accessions so the full
anchor flow can run — a *resolution front-end*, not a removal of the anchor.

Chain (all endpoints verified live 2026-12):

1. ``xref:refseq-<acc>`` on /uniprotkb/search — works for accessions that
   UniProtKB entries carry as cross-references (curated NP_/XP_ RefSeq).
2. Sequence bridge via UniParc — fetch the sequence from NCBI, md5 it, and
   query /uniparc/search ``checksum:<md5>``; the hit's
   ``uniProtKBAccessions`` lists every UniProtKB entry sharing that exact
   sequence (versions stripped; preference: same-organism reviewed > reviewed >
    same-organism > first, organism parsed from the NCBI FASTA header).
    Mandatory for XP_/WP_
   predicted RefSeq (UniProtKB entries do not list those xrefs) and for
   FASTA input.

If UniParc knows the sequence but no UniProtKB entry claims it, the result
carries the UniParc id and (for NCBI inputs) the fetched sequence: the caller
builds a *degraded* record — sequence kept, sequence-keyed sources still run,
UniProt-keyed sources skip cleanly via their ``enabled()`` gates.

The old UniProt idmapping API is dead (``/idmapping/stream`` -> 404; the async
run/status/results job never completes) and is deliberately not used.
"""

from __future__ import annotations

import hashlib
import logging
import re
from dataclasses import dataclass, field
from typing import Any

from pifbif.plugins.base import PluginContext

log = logging.getLogger("pifbif.resolve")

# RefSeq protein accession prefixes: NP (reviewed), XP (predicted), WP
# (non-redundant), YP/ZP (chromosome-annotated), AP (alternate assembly).
# GenBank/ENA translations (e.g. AAA16334) are indistinguishable from gene
# symbols by shape and are not matched here — they resolve via FASTA input.
NCBI_PROTEIN_RE = re.compile(r"(?:NP|XP|WP|YP|ZP|AP)_[0-9]+(?:\.[0-9]+)?", re.IGNORECASE)

# UniProt FASTA header convention: "sp|P68871|HBB_HUMAN ..." / "tr|A0A...|..."
_UNIPROT_HEADER_RE = re.compile(r"^(?:sp|tr)\|([A-Za-z0-9]+)\|", re.IGNORECASE)


def uniprot_acc_from_fasta_header(header: str | None) -> str | None:
    """``'sp|P68871|HBB_HUMAN hemoglobin...'`` -> ``'P68871'``.

    Only the explicit UniProt header convention (``sp|``/``tr|`` prefix)
    counts; a bare gene symbol or description never matches.
    """
    if not header:
        return None
    m = _UNIPROT_HEADER_RE.match(header.strip())
    return m.group(1) if m else None

# Cap on candidates batch-checked for review status (one OR query).
_MAX_REVIEW_CHECK = 25


@dataclass
class ResolveResult:
    """Outcome of an identity-resolution attempt."""

    uniprot: str | None = None  # best UniProtKB accession (reviewed preferred)
    candidates: list[str] = field(default_factory=list)  # all UniProtKB accessions seen
    method: str | None = None  # xref_search | sequence_uniparc | uniparc_checksum | None
    uniparc_id: str | None = None
    sequence: str | None = None  # NCBI-fetched sequence (chain step 2), if any
    organism: str | None = None  # organism parsed from the NCBI FASTA header, if any
    note: str | None = None


def strip_version(acc: str) -> str:
    """``'NP_000509.1'`` -> ``'NP_000509'``; ``'P68871'`` unchanged."""
    return acc.split(".", 1)[0]


def _uniprot_search(ctx: PluginContext, query: str, size: int = 10) -> list[dict[str, Any]]:
    """Run a /uniprotkb/search query; return ``results`` (entryType comes free)."""
    url = f"{ctx.config.sources.uniprot.base_url}/uniprotkb/search"
    payload = ctx.http.get_json(url, params={
        "query": query, "format": "json", "size": size,
        "fields": "accession,id,organism_name",
    })
    return list(payload.get("results") or [])


def _uniparc_by_checksum(ctx: PluginContext, md5: str) -> dict[str, Any] | None:
    """UniParc search by sequence md5; return the first hit or None."""
    url = f"{ctx.config.sources.uniparc.base_url}/uniparc/search"
    payload = ctx.http.get_json(url, params={
        "query": f"checksum:{md5}", "format": "json", "size": 1,
    })
    results = payload.get("results") or []
    return results[0] if results else None


def _pick_reviewed(results: list[dict[str, Any]]) -> str | None:
    """Choose the reviewed accession from search results carrying entryType."""
    accs = [str(r.get("primaryAccession") or "") for r in results]
    accs = [a for a in accs if a]
    for r in results:
        if "uniprotkb reviewed" in str(r.get("entryType") or "").lower():
            return str(r.get("primaryAccession"))
    return accs[0] if accs else None


def _is_reviewed_entry(entry: dict[str, Any]) -> bool:
    return "uniprotkb reviewed" in str(entry.get("entryType") or "").lower()


def _scientific_name(entry: dict[str, Any]) -> str:
    return str((entry.get("organism") or {}).get("scientificName") or "")


def _reviewed_first(ctx: PluginContext, accs: list[str], organism: str | None = None) -> str:
    """Choose the best candidate accession, given optional organism context.

    UniParc's ``uniProtKBAccessions`` carries no review status or organism, so
    batch-query entryType + organism for the candidates and prefer, in order:
    (1) reviewed AND same organism, (2) reviewed, (3) same organism, (4) first
    candidate. ``organism`` is the NCBI input's organism (parsed from the
    efetch FASTA header); without it the choice is reviewed-then-first, the
    historical behaviour. A failed preference query must not lose the
    resolution: fall back to the first candidate.
    """
    if len(accs) == 1:
        return accs[0]
    query = " OR ".join(f"accession:{a}" for a in accs[:_MAX_REVIEW_CHECK])
    try:
        results = _uniprot_search(ctx, query, size=min(len(accs), _MAX_REVIEW_CHECK))
    except Exception as exc:
        log.warning("review-status batch query failed: %s", exc)
        return accs[0]
    found = {
        str(r.get("primaryAccession")): r for r in results if r.get("primaryAccession")
    }
    want = (organism or "").strip().lower()
    tiers = (
        lambda e: _is_reviewed_entry(e) and bool(want) and _scientific_name(e).lower() == want,
        _is_reviewed_entry,
        lambda e: bool(want) and _scientific_name(e).lower() == want,
    )
    for tier in tiers:
        for acc in accs:  # candidate order within a tier
            entry = found.get(acc)
            if entry and tier(entry):
                return acc
    return accs[0]


# Trailing "[Organism name]" of an NCBI FASTA header, e.g.
# ">XP_003819077.1 hemoglobin subunit beta [Pan paniscus]"
_NCBBI_ORG_RE = re.compile(r"\[([^\]]+)\]\s*$")


def fetch_ncbi_fasta(config, acc: str) -> tuple[str | None, str | None]:
    """Fetch a protein from NCBI by accession (efetch fasta).

    Returns ``(sequence, organism)``; ``organism`` is parsed from the trailing
    ``[Organism]`` of the FASTA header and may be None. ``(None, None)`` on
    any fetch failure.
    """
    from pifbif.ncbi import NcbiClient

    try:
        text = NcbiClient(config).efetch("protein", acc, rettype="fasta", retmode="text")
    except Exception as exc:
        log.warning("NCBI efetch failed for %s: %s", acc, exc)
        return None, None
    seq = "".join(
        line.strip() for line in text.splitlines()
        if line.strip() and not line.startswith(">")
    ).upper() or None
    organism = None
    for line in text.splitlines():
        if line.startswith(">"):
            m = _NCBBI_ORG_RE.search(line)
            if m:
                organism = m.group(1).strip()
            break
    return seq, organism


def _result_from_uniparc_hit(
    ctx: PluginContext, hit: dict[str, Any], sequence: str | None,
    organism: str | None = None,
) -> ResolveResult:
    """Turn a UniParc search hit into a ResolveResult (versions stripped)."""
    upi = str(hit.get("uniParcId") or "") or None
    accs: list[str] = []
    for raw in hit.get("uniProtKBAccessions") or []:
        acc = strip_version(str(raw))
        if acc and acc not in accs:
            accs.append(acc)
    if not accs:
        return ResolveResult(
            uniparc_id=upi, sequence=sequence, organism=organism,
            method="uniparc_checksum", note="uniparc_only_no_uniprotkb",
        )
    return ResolveResult(
        uniprot=_reviewed_first(ctx, accs, organism), candidates=accs, uniparc_id=upi,
        sequence=sequence, organism=organism, method="sequence_uniparc",
    )


def resolve_sequence(ctx: PluginContext, md5: str) -> ResolveResult:
    """Sequence md5 -> UniParc -> UniProtKB accessions (FASTA fallback path)."""
    hit = _uniparc_by_checksum(ctx, md5)
    if not hit:
        return ResolveResult(note="not_in_uniparc")
    return _result_from_uniparc_hit(ctx, hit, sequence=None)


def resolve_ncbi_protein(ctx: PluginContext, acc: str) -> ResolveResult:
    """NCBI protein accession -> UniProtKB accession.

    Step 1 is the direct cross-reference search; step 2 is the
    NCBI-sequence -> UniParc checksum bridge (needed for XP_/WP_ predictions
    and for accessions UniProtKB does not carry as xrefs).
    """
    # 1. cross-reference search (with and without the version suffix)
    try:
        for candidate in dict.fromkeys([acc, strip_version(acc)]):
            results = _uniprot_search(ctx, f"xref:refseq-{candidate}", size=10)
            if results:
                accs = [str(r.get("primaryAccession") or "") for r in results]
                accs = [a for a in dict.fromkeys(accs) if a]
                return ResolveResult(
                    uniprot=_pick_reviewed(results) or accs[0],
                    candidates=accs, method="xref_search",
                )
    except Exception as exc:
        log.warning("xref search failed for %s: %s", acc, exc)

    # 2. sequence bridge via UniParc
    seq, organism = fetch_ncbi_fasta(ctx.config, acc)
    if not seq:
        return ResolveResult(note="ncbi_fetch_failed", organism=organism)
    md5 = hashlib.md5(seq.encode()).hexdigest()
    hit = _uniparc_by_checksum(ctx, md5)
    if not hit:
        return ResolveResult(sequence=seq, organism=organism, note="not_in_uniparc")
    return _result_from_uniparc_hit(ctx, hit, sequence=seq, organism=organism)
