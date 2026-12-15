"""Light analysis plugin (no GPU, no downloads).

Computes sequence/DNA statistics, GO/domain/interaction summaries, enzyme
summary, record completeness, and the v1 grouping flag ``loc``
(standard localization else predicted).
"""

from __future__ import annotations

from pifbif.models import (
    AnalysisSummary,
    DnaStats,
    DomainSummary,
    EnzymeSummary,
    GoSummary,
    InteractionSummary,
    SequenceStats,
)
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult

# Average monomer residue masses (Da).
AA_MASS = {
    "A": 89.09, "R": 156.19, "N": 114.10, "D": 115.09, "C": 103.14,
    "E": 129.12, "Q": 128.13, "G": 75.07, "H": 137.14, "I": 113.16,
    "L": 113.16, "K": 128.17, "M": 131.20, "F": 147.18, "P": 97.12,
    "S": 87.08, "T": 101.10, "W": 186.21, "Y": 163.18, "V": 99.13,
}
# Approximate side-chain pKa values (biochemistry tables).
ACIDIC_PKA = {"D": 3.9, "E": 4.2, "N": 8.8, "Q": 10.5}
BASIC_PKA = {"K": 10.8, "R": 12.5, "H": 6.0}
NTERM_PKA, CTERM_PKA = 9.0, 2.3

# Top-level sections counted for completeness.
COMPLETENESS_SECTIONS = (
    "organism", "gene", "accessions", "sequence", "dna", "localization",
    "function", "subcellular_location", "domains", "ptms", "variants",
    "disease", "interactions", "enzyme", "pathways", "references",
)


def _net_charge(seq: str, ph: float) -> float:
    charge = 10 ** (NTERM_PKA - ph) / (1 + 10 ** (NTERM_PKA - ph))  # N-terminus
    charge -= 10 ** (ph - CTERM_PKA) / (1 + 10 ** (ph - CTERM_PKA))  # C-terminus
    for aa, pka in ACIDIC_PKA.items():
        charge -= seq.count(aa) * 10 ** (pka - ph) / (1 + 10 ** (pka - ph))
    for aa, pka in BASIC_PKA.items():
        charge += seq.count(aa) * 10 ** (ph - pka) / (1 + 10 ** (ph - pka))
    return charge


def _isoelectric_point(seq: str) -> float | None:
    """Bisection for the pH where net charge is zero."""
    lo, hi = 0.0, 14.0
    if _net_charge(seq, lo) * _net_charge(seq, hi) > 0:
        return None
    for _ in range(60):
        mid = (lo + hi) / 2
        if _net_charge(seq, lo) * _net_charge(seq, mid) <= 0:
            hi = mid
        else:
            lo = mid
    return round((lo + hi) / 2, 2)


def _sequence_stats(record) -> SequenceStats | None:
    seq = record.sequence.seq
    if not seq:
        return None
    length = len(seq)
    mw = sum(AA_MASS.get(aa, 110.0) for aa in seq) + 18.02  # + water
    composition = {aa: round(seq.count(aa) / length, 4) for aa in sorted(set(seq))}
    return SequenceStats(
        length=length,
        molecular_weight=round(mw, 1),
        pi=_isoelectric_point(seq),
        aa_composition=composition,
    )


def _dna_stats(record) -> DnaStats | None:
    seq = record.dna.seq
    if not seq:
        return None
    codons: dict[str, int] = {}
    for i in range(0, len(seq) - 2, 3):
        codons[seq[i : i + 3]] = codons.get(seq[i : i + 3], 0) + 1
    total = max(sum(codons.values()), 1)
    return DnaStats(
        length=len(seq),
        gc=record.dna.gc,
        codon_usage={c: round(n / total, 4) for c, n in sorted(codons.items(), key=lambda kv: -kv[1])},
    )


def _go_summary(record) -> GoSummary | None:
    if not record.function:
        return None
    counts: dict[str, int] = {}
    for f in record.function:
        key = f.category or "uncategorized"
        counts[key] = counts.get(key, 0) + 1
    top = [
        {"term": f.term, "category": f.category, "go_id": f.go_id}
        for f in record.function[:10]
    ]
    return GoSummary(top_terms=top, counts=counts)


def _domain_summary(record) -> DomainSummary | None:
    if not record.domains:
        return None
    top = sorted(
        (
            {"id": d.id, "name": d.name, "database": d.database, "evalue": d.evalue}
            for d in record.domains
        ),
        key=lambda d: (d["evalue"] is None, d["evalue"] if d["evalue"] is not None else 0.0),
    )[:10]
    return DomainSummary(count=len(record.domains), top=top)


def _interaction_summary(record) -> InteractionSummary | None:
    if not record.interactions:
        return None
    top = sorted(
        (
            {"partner": i.partner, "partner_name": i.partner_name, "score": i.score}
            for i in record.interactions
        ),
        key=lambda i: (i["score"] is None, -(i["score"] or 0.0)),
    )[:10]
    return InteractionSummary(count=len(record.interactions), top=top)


def _enzyme_summary(record) -> EnzymeSummary | None:
    if not record.enzyme.ec and not record.enzyme.kinetics and not record.pathways:
        return None
    return EnzymeSummary(
        ec=record.enzyme.ec,
        pathway_count=len(record.pathways),
        kinetic_count=len(record.enzyme.kinetics),
    )


def _completeness(record) -> float:
    filled = 0
    for section in COMPLETENESS_SECTIONS:
        value = getattr(record, section)
        if value:
            filled += 1
    return round(filled / len(COMPLETENESS_SECTIONS), 3)


class AnalysisPlugin(BasePlugin):
    """Light, deterministic analysis of the accumulated record."""

    name = "analysis"
    version = "0.1.0"
    kind = PluginKind.ANALYSIS
    module = "pifbif.plugins.analysis"
    default = True

    def run(self, record, ctx: PluginContext) -> PluginResult:
        notes: list[str] = []
        seq_stats = _sequence_stats(record)
        if not seq_stats:
            notes.append("no sequence available")
        record.analysis = AnalysisSummary(
            sequence_stats=seq_stats,
            dna_stats=_dna_stats(record),
            go_summary=_go_summary(record),
            domain_summary=_domain_summary(record),
            interaction_summary=_interaction_summary(record),
            enzyme_summary=_enzyme_summary(record),
            completeness=_completeness(record),
            notes=notes,
        )
        # v1 grouping flag: localization (standard else predicted)
        record.flags["loc"] = record.localization.effective
        return PluginResult(
            status="ok",
            data={"completeness": record.analysis.completeness, "loc": record.flags["loc"]},
        )
