"""ClinVar source plugin (via NCBI E-utilities).

Live API reality (verified 2026-12): ``esearch db=clinvar`` on ``<gene>[gene]``
(+ optional ``<taxon>[Taxonomy ID]``) followed by ``esummary`` returns
per-variation records: title (HGVS), obj_type, accession, protein_change,
molecular_consequence_list and ``germline_classification`` (description,
review_status, trait_set). Rate-limited through ``NcbiClient`` (3 req/s).
"""

from __future__ import annotations

from pifbif.http import HttpError
from pifbif.models import Disease, Variant
from pifbif.ncbi import NcbiClient
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class ClinvarPlugin(BasePlugin):
    """Clinical variants + interpretations from ClinVar."""

    name = "clinvar"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.clinvar"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        rec = ctx.record
        return bool(rec is not None and (rec.gene.primary or rec.query.type == "gene"))

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.clinvar
        gene = record.gene.primary or (
            record.query.value if record.query.type == "gene" else None
        )
        if not gene:
            return PluginResult(status="skipped", error="no gene symbol to search ClinVar")
        ncbi = NcbiClient(ctx.config)
        taxon = record.organism.taxon_id
        term = f"{gene}[gene]" + (f" AND {taxon}[Taxonomy ID]" if taxon else "")
        try:
            uids = ncbi.esearch("clinvar", term, retmax=cfg.max_variants)
        except HttpError:
            uids = []
        if not uids:
            return PluginResult(status="ok", data={"clinvar_variants": 0}, raw={"uids": []})
        summary = ncbi.esummary("clinvar", ",".join(uids))
        now = ctx.http.now()
        variants: list[Variant] = []
        diseases: list[Disease] = []
        seen_traits: set[str] = set()
        for uid in summary.get("uids", []):
            rec = summary.get(uid) or {}
            title = rec.get("title")
            gc = rec.get("germline_classification") or {}
            significance = gc.get("description")
            obj_type = rec.get("obj_type")
            desc_bits = [
                b for b in (obj_type, rec.get("protein_change"), significance) if b
            ]
            if rec.get("accession"):
                desc_bits.append(str(rec["accession"]))
            variants.append(
                Variant(
                    position=title,
                    type=significance or obj_type,
                    description="; ".join(desc_bits) or None,
                    source="clinvar",
                    fetched_at=now,
                )
            )
            for trait in gc.get("trait_set") or []:
                if not isinstance(trait, dict):
                    continue
                name = trait.get("trait_name") or trait.get("name")
                if not name or name in seen_traits:
                    continue
                if len(diseases) >= cfg.max_diseases:
                    break
                seen_traits.add(name)
                diseases.append(
                    Disease(
                        id=str(trait.get("id") or trait.get("trait_id") or "") or None,
                        name=name,
                        source="clinvar",
                        fetched_at=now,
                    )
                )
        record.variants.extend(variants)
        record.disease.extend(diseases)
        return PluginResult(
            status="ok",
            data={"clinvar_variants": len(variants), "clinvar_diseases": len(diseases)},
            raw={"uids": uids},
        )
