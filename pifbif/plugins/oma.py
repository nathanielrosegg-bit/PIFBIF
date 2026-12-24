"""OMA source plugin (ortholog groups).

Live API reality (verified 2026-12): ``GET https://omabrowser.org/api/protein/<acc>/``
returns the OMA entry; orthologs come from the sub-route
``/protein/<acc>/orthologs/`` — a list of ortholog-group members with
species, OMA/HOG group ids and sequence lengths. Capped at ``max_orthologs``.
"""

from __future__ import annotations

from pifbif.http import HttpError
from pifbif.models import Ortholog
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class OmaPlugin(BasePlugin):
    """Orthologs from the OMA orthologous-group database."""

    name = "oma"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.oma"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.oma
        acc = record.accessions.uniprot
        url = f"{cfg.base_url}/protein/{acc}/orthologs/"
        try:
            orthos = ctx.http.get_json(url)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no OMA entry for {acc}")
            raise
        now = ctx.http.now()
        items: list[Ortholog] = []
        for o in (orthos or [])[: cfg.max_orthologs]:
            species = o.get("species") or {}
            items.append(
                Ortholog(
                    omaid=o.get("omaid"),
                    canonical_id=o.get("canonicalid"),
                    species=species.get("species"),
                    taxon_id=species.get("taxon_id"),
                    oma_group=o.get("oma_group"),
                    hog_id=o.get("oma_hog_id"),
                    sequence_length=o.get("sequence_length"),
                    fetched_at=now,
                )
            )
        record.orthologs.extend(items)
        return PluginResult(
            status="ok",
            data={"orthologs": len(items)},
            raw={"n_orthologs": len(orthos or [])},
        )
