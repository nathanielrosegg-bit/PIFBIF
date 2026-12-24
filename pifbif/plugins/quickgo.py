"""QuickGO (Gene Ontology) source plugin.

Live API reality (verified 2026-12): ``GET
https://www.ebi.ac.uk/QuickGO/services/annotation/search?geneProductId=UniProtKB:<acc>``
returns paged annotations (goId, goName — sometimes null, goAspect,
evidenceCode, qualifier, assignedBy). GO ids already on the record (added by
the UniProt anchor) are skipped, so QuickGO contributes the evidence-level
remainder; one page caps at 100 annotations.
"""

from __future__ import annotations

from pifbif.http import HttpError
from pifbif.models import FunctionAnnotation
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult

# QuickGO goAspect -> FunctionAnnotation category.
ASPECT_CATEGORY = {"P": "BP", "F": "MF", "C": "CC"}


class QuickgoPlugin(BasePlugin):
    """GO annotations with evidence codes (QuickGO)."""

    name = "quickgo"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.quickgo"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.quickgo
        acc = record.accessions.uniprot
        url = f"{cfg.base_url}/annotation/search"
        params = {"geneProductId": f"UniProtKB:{acc}", "limit": min(cfg.max_terms, 100)}
        try:
            payload = ctx.http.get_json(url, params=params)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no QuickGO annotations for {acc}")
            raise
        now = ctx.http.now()
        existing = {f.go_id for f in record.function if f.go_id}
        added = 0
        for a in payload.get("results") or []:
            go_id = a.get("goId")
            if not go_id or go_id in existing:
                continue
            existing.add(go_id)
            desc_bits = []
            for key in ("qualifier", "evidenceCode", "assignedBy"):
                if a.get(key):
                    desc_bits.append(str(a[key]))
            record.function.append(
                FunctionAnnotation(
                    go_id=go_id,
                    term=a.get("goName"),
                    category=ASPECT_CATEGORY.get(a.get("goAspect")),
                    description="; ".join(desc_bits) or None,
                    source="quickgo",
                    fetched_at=now,
                )
            )
            added += 1
            if added >= cfg.max_terms:
                break
        hits = payload.get("numberOfHits")
        return PluginResult(
            status="ok",
            data={"quickgo_terms_added": added, "quickgo_hits": hits},
            raw={"numberOfHits": hits},
        )
