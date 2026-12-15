"""InterPro source plugin.

Live API reality (verified 2026-09): per-protein hits are only available via
``POST https://www.ebi.ac.uk/interpro/matches/api/matches`` with a JSON body
``{"md5": ["<sequence md5>"]}``. The legacy per-entry REST endpoints are gone.
Matches whose ``signature.entry`` is null are unintegrated library noise
(e.g. PIRSR) and are filtered out; the integrated set is kept.
"""

from __future__ import annotations

import json
from typing import Any

from pifbif.models import Domain
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


def fetch_matches(ctx: PluginContext, md5: str) -> list[dict[str, Any]]:
    """POST the sequence md5 to the InterPro matches API; return matches[]."""
    cfg = ctx.config.sources.interpro
    url = f"{cfg.base_url}/matches/api/matches"
    raw = ctx.http.post_json(url, {"md5": [md5]})
    payload = json.loads(raw)
    results = payload.get("results") or []
    if not results:
        return []
    return list(results[0].get("matches") or [])


class InterproPlugin(BasePlugin):
    """Integrated domain/family matches from the InterPro matches API."""

    name = "interpro"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.interpro"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.sequence.seq)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        if not record.sequence.md5:
            return PluginResult(status="skipped", error="no sequence md5 available")
        matches = fetch_matches(ctx, record.sequence.md5)
        now = ctx.http.now()

        domains: list[Domain] = []
        by_library: dict[str, int] = {}
        integrated = 0
        for m in matches:
            sig = m.get("signature") or {}
            lib = (sig.get("signatureLibraryRelease") or {}).get("library") or "unknown"
            by_library[lib] = by_library.get(lib, 0) + 1
            entry = sig.get("entry")
            if entry is None:
                continue  # unintegrated noise
            integrated += 1
            locations = m.get("locations") or [{}]
            loc = locations[0] if locations else {}
            domains.append(
                Domain(
                    id=sig.get("accession") or "unknown",
                    name=sig.get("name") or sig.get("description") or "unknown",
                    start=loc.get("start"),
                    end=loc.get("end"),
                    evalue=m.get("evalue"),
                    method=sig.get("type"),
                    database="interpro",
                    source="interpro",
                    fetched_at=now,
                )
            )

        record.domains.extend(domains)
        record.interpro_summary = {
            "total_matches": len(matches),
            "integrated": integrated,
            "by_library": by_library,
        }
        return PluginResult(
            status="ok",
            data={"domains_added": len(domains), "interpro_summary": record.interpro_summary},
            raw={"n_matches": len(matches)},
        )
