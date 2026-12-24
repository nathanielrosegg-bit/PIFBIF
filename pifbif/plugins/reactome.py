"""Reactome source plugin.

Live API reality (verified 2026-12): the ContentService mapping endpoint
(``/ContentService/mapping/UniProt/<acc>/pathways``) has been removed, and
``/ContentService/search/query`` returns only the protein's own
ReferenceGeneProduct entries — no protein -> pathway route exists. Pathway
membership is therefore read from UniProt's Reactome cross-references
(database ``Reactome``; ids like ``R-HSA-111448`` plus a ``PathwayName``
property) via one cached UniProt entry fetch per record.
"""

from __future__ import annotations

from pifbif.http import HttpError
from pifbif.models import Pathway
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class ReactomePlugin(BasePlugin):
    """Curated pathway membership (Reactome, via UniProt xrefs)."""

    name = "reactome"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.reactome"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.reactome
        acc = record.accessions.uniprot
        url = f"{ctx.config.sources.uniprot.base_url}/uniprotkb/{acc}.json"
        try:
            entry = ctx.http.get_json(url)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no UniProt entry for {acc}")
            raise
        now = ctx.http.now()
        n_xrefs = 0
        pathways: list[Pathway] = []
        for xref in entry.get("uniProtKBCrossReferences") or []:
            if xref.get("database") != "Reactome":
                continue
            n_xrefs += 1
            if len(pathways) >= cfg.max_pathways:
                continue
            name = None
            for prop in xref.get("properties") or []:
                if prop.get("key") == "PathwayName":
                    name = prop.get("value")
                    break
            pathways.append(
                Pathway(
                    id=str(xref.get("id")),
                    name=name,
                    database="reactome",
                    source="reactome",
                    fetched_at=now,
                )
            )
        record.pathways.extend(pathways)
        return PluginResult(
            status="ok",
            data={"reactome_pathways": len(pathways)},
            raw={"n_reactome_xrefs": n_xrefs},
        )
