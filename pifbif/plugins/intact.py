"""IntAct source plugin (curated interactions via PSICQUIC).

Live API reality (verified 2026-12): the PSICQUIC service answers plain
accession queries (``/search/query/<acc>``) with MITAB rows; the
``id:xref:uniprot:<acc>`` form returns 200 with an empty body. MITAB columns
are tab-separated (15 observed): 0/1 = interactor A/B (``uniprotkb:<acc>`` or
complex ``intact:EBI-...|uniprotkb:...``), 4/5 = aliases, 9 = interaction
type, 10 = source db, 11 = interaction AC, 12 = confidence value.
"""

from __future__ import annotations

from pifbif.models import Interaction
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


def _clean_id(value: str | None) -> str:
    """``uniprotkb:P04637`` -> ``P04637``; complex/other ids kept as-is."""
    v = (value or "").strip()
    if v.startswith("uniprotkb:"):
        return v.split(":", 1)[1]
    return v


def _partner_from_complex(value: str) -> str:
    """Prefer the first uniprotkb member of a complex id string."""
    if "|" not in value:
        return value
    parts = [p for p in value.split("|") if p.startswith("uniprotkb:")]
    return _clean_id(parts[0]) if parts else value.split("|")[0]


class IntactPlugin(BasePlugin):
    """Curated, evidence-backed binary interactions (IntAct/IMEx)."""

    name = "intact"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.intact"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.intact
        acc = record.accessions.uniprot
        url = f"{cfg.base_url}/query/{acc}"
        raw = ctx.http.get(url, params={"firstResult": 0, "maxResults": cfg.max_interactions})
        text = raw.decode("utf-8", errors="replace")
        now = ctx.http.now()
        interactions: list[Interaction] = []
        seen: set[str] = set()
        n_lines = 0
        for line in text.splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            n_lines += 1
            cols = line.split("\t")
            if len(cols) < 3:
                continue
            id_a, id_b = _clean_id(cols[0]), _clean_id(cols[1])
            if acc not in (id_a, id_b):
                continue
            partner = id_b if id_a == acc else id_a
            partner = _partner_from_complex(partner)
            if not partner or partner == acc or partner in seen:
                continue  # skip pure self-rows and duplicates
            seen.add(partner)
            evidence_bits = []
            for idx in (9, 10, 11):  # interaction type | source db | AC
                if len(cols) > idx and cols[idx]:
                    evidence_bits.append(cols[idx])
            score = None
            if len(cols) > 12:
                try:
                    score = float(cols[12])
                except ValueError:
                    score = None
            interactions.append(
                Interaction(
                    partner=partner,
                    partner_name=_clean_id(cols[4]) if len(cols) > 4 and cols[4] else None,
                    score=score,
                    evidence="|".join(evidence_bits) or None,
                    source="intact",
                    fetched_at=now,
                )
            )
            if len(interactions) >= cfg.max_interactions:
                break
        record.interactions.extend(interactions)
        return PluginResult(
            status="ok",
            data={"intact_interactions": len(interactions)},
            raw={"n_mitab_rows": n_lines},
        )
