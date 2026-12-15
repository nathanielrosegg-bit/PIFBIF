"""Pfam source plugin.

Live API reality (verified 2026-09): the Pfam REST API is dead (``/api/`` root
and docs both 404). Pfam hits are therefore obtained from the InterPro
matches API (same POST endpoint, shared HTTP cache) filtered to Pfam
signatures.
"""

from __future__ import annotations

from typing import Any

from pifbif.models import Domain
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult
from pifbif.plugins.interpro import fetch_matches


def _is_pfam(match: dict[str, Any]) -> bool:
    sig = match.get("signature") or {}
    if match.get("source") == "Pfam":
        return True
    lib = (sig.get("signatureLibraryRelease") or {}).get("library")
    if lib == "Pfam":
        return True
    return str(sig.get("accession", "")).startswith("PF")


class PfamPlugin(BasePlugin):
    """Pfam family/HMM hits (via the InterPro matches API)."""

    name = "pfam"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.pfam"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.sequence.seq)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        if not record.sequence.md5:
            return PluginResult(status="skipped", error="no sequence md5 available")
        cfg = ctx.config.sources.pfam
        matches = [m for m in fetch_matches(ctx, record.sequence.md5) if _is_pfam(m)]
        now = ctx.http.now()

        domains: list[Domain] = []
        for m in matches[: cfg.max_hits]:
            sig = m.get("signature") or {}
            locations = m.get("locations") or [{}]
            loc = locations[0] if locations else {}
            domains.append(
                Domain(
                    id=sig.get("accession") or "unknown",
                    name=sig.get("name") or "unknown",
                    start=loc.get("start"),
                    end=loc.get("end"),
                    evalue=m.get("evalue"),
                    method="pfam_hmm",
                    database="pfam",
                    source="pfam",
                    fetched_at=now,
                )
            )
        record.domains.extend(domains)
        return PluginResult(
            status="ok",
            data={"pfam_hits": len(domains)},
            raw={"n_pfam_matches": len(matches)},
        )
