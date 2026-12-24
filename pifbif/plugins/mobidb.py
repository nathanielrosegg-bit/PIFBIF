"""MobiDB source plugin (intrinsic disorder).

Live API reality (verified 2026-12): the API lives at ``https://mobidb.org/api/v1``
(OpenAPI spec: ``/api/openapi-v1.json``). Per-protein annotations come from
``GET /protein/<acc>/features``: a flat list of 1-based-inclusive regions
(disorder, domains, lipidation sites, per-residue conservation/entropy...).
Only ``disorder`` regions are kept (domains are covered by InterPro/Pfam).
"""

from __future__ import annotations

from pifbif.http import HttpError
from pifbif.models import DisorderRegion
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class MobidbPlugin(BasePlugin):
    """Intrinsically disordered regions (MobiDB, aggregates DisProt)."""

    name = "mobidb"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.mobidb"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.mobidb
        acc = record.accessions.uniprot
        url = f"{cfg.base_url}/protein/{acc}/features"
        try:
            payload = ctx.http.get_json(url)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no MobiDB entry for {acc}")
            raise
        annotations = payload.get("annotations") or []
        now = ctx.http.now()
        regions: list[DisorderRegion] = []
        for a in annotations:
            if a.get("feature") != "disorder":
                continue
            start, end = a.get("start"), a.get("end")
            if not isinstance(start, int) or not isinstance(end, int):
                continue
            regions.append(
                DisorderRegion(
                    start=start,
                    end=end,
                    evidence=a.get("evidence"),
                    source=a.get("source"),
                    fetched_at=now,
                )
            )
        record.disorder.extend(regions)
        return PluginResult(
            status="ok",
            data={"disorder_regions": len(regions)},
            raw={"n_annotations": len(annotations)},
        )
