"""Human Protein Atlas source plugin.

Live API reality (verified 2026-12): ``GET
https://www.proteinatlas.org/search/<query>?format=json`` answers accession or
gene-symbol searches with the full HPA annotation row — "Subcellular main
location" / "Subcellular additional location" lists and a "Disease
involvement" list. Human proteins only (enabled() gates on taxon 9606).
"""

from __future__ import annotations

from urllib.parse import quote

from pifbif.http import HttpError
from pifbif.models import Disease, SubcellularLocation
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class HpaPlugin(BasePlugin):
    """Subcellular location + disease involvement (Human Protein Atlas)."""

    name = "hpa"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.hpa"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        rec = ctx.record
        if rec is None:
            return False
        org = (rec.organism.scientific_name or "").lower()
        return rec.organism.taxon_id == 9606 or "homo sapiens" in org

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.hpa
        q = record.accessions.uniprot or record.gene.primary
        if not q:
            return PluginResult(status="skipped", error="no accession or gene symbol")
        url = f"{cfg.base_url}/{quote(q)}"
        try:
            rows = ctx.http.get_json(url, params={"format": "json"})
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no HPA entry for {q}")
            raise
        row = None
        for candidate in rows or []:
            uniprots = candidate.get("Uniprot") or []
            if not record.accessions.uniprot or record.accessions.uniprot in uniprots:
                row = candidate
                break
        if row is None and rows:
            row = rows[0]
        if row is None:
            return PluginResult(status="skipped", error=f"no HPA row for {q}")
        now = ctx.http.now()
        locations = list(row.get("Subcellular main location") or []) + list(
            row.get("Subcellular additional location") or []
        )
        n_loc = 0
        for loc in locations:
            if isinstance(loc, str) and loc:
                record.subcellular_location.append(
                    SubcellularLocation(
                        location=loc, evidence="HPA", source="hpa", fetched_at=now
                    )
                )
                n_loc += 1
        n_disease = 0
        for d in row.get("Disease involvement") or []:
            name = d if isinstance(d, str) else (d.get("disease") if isinstance(d, dict) else None)
            if name:
                record.disease.append(Disease(name=name, source="hpa", fetched_at=now))
                n_disease += 1
        return PluginResult(
            status="ok",
            data={"hpa_locations": n_loc, "hpa_diseases": n_disease},
            raw={"gene": row.get("Gene"), "protein_class": row.get("Protein class")},
        )
