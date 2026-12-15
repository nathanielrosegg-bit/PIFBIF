"""STRING interaction source plugin.

Live API reality (verified 2026-09): the old ``/api/12/...`` paths are gone.
The API now lives at ``https://string-db.org/api/<format>/<method>`` and the
``interaction`` method has been replaced by ``interaction_partners``. Flow:
``get_string_ids`` (map identifier -> STRING id) then ``interaction_partners``
(top partners by combined score).
"""

from __future__ import annotations

from pifbif.models import Interaction
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class StringPlugin(BasePlugin):
    """High-confidence protein-protein interaction partners."""

    name = "string"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.string"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return ctx.record is not None

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.string
        taxon = cfg.species or (
            str(record.organism.taxon_id) if record.organism.taxon_id else None
        )
        if not taxon:
            return PluginResult(
                status="skipped", error="no NCBI taxon id available for STRING"
            )

        identifier = record.accessions.uniprot or record.gene.primary or record.query.value
        base = cfg.base_url.rstrip("/")

        mapping = ctx.http.get_json(
            f"{base}/json/get_string_ids",
            params={"identifiers": identifier, "species": taxon},
        )
        if not mapping or not mapping[0].get("stringId"):
            return PluginResult(
                status="error", error=f"STRING could not map identifier {identifier!r}"
            )
        string_id = mapping[0]["stringId"]

        partners = ctx.http.get_json(
            f"{base}/json/interaction_partners",
            params={
                "identifiers": string_id,
                "species": taxon,
                "limit": cfg.max_interactions,
                "required_score": 400,
            },
        )
        now = ctx.http.now()
        interactions = [
            Interaction(
                partner=row.get("stringId_B", ""),
                partner_name=row.get("preferredName_B"),
                score=row.get("score"),
                evidence="string",
                source="string",
                fetched_at=now,
            )
            for row in partners
            if row.get("stringId_B")
        ]
        record.interactions.extend(interactions)
        return PluginResult(
            status="ok",
            data={"string_id": string_id, "interactions_added": len(interactions)},
            raw={"string_id": string_id, "n_partners": len(partners)},
        )
