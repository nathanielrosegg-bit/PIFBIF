"""BRENDA enzyme kinetics source plugin (token-gated).

BRENDA requires a free API token (``PIFBIF_BRENDA_TOKEN``); without one the
plugin is skipped and recorded in provenance. The REST v1 endpoint shapes
are parsed defensively because they cannot be verified without a token.
"""

from __future__ import annotations

from typing import Any

import requests

from pifbif.models import KineticConstant
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


def _float(value: Any) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


class BrendaPlugin(BasePlugin):
    """Enzyme kinetic constants (kcat, Km) from BRENDA."""

    name = "brenda"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.brenda"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return ctx.config.plugin_enabled("brenda")

    def run(self, record, ctx: PluginContext) -> PluginResult:
        ec = record.enzyme.ec
        if not ec:
            return PluginResult(status="skipped", error="no EC number available")

        cfg = ctx.config.sources.brenda
        headers = {
            "X-BRENDA-APIKEY": cfg.token,
            "X-BRENDA-CLIENT": "PIFBIF",
            "User-Agent": ctx.config.http.user_agent,
        }
        base = cfg.base_url.rstrip("/")
        now = ctx.http.now()

        # Try kinetic data first, then generic enzyme info as fallback.
        payload: Any = None
        last_error: str | None = None
        for path in (f"{base}/kinetic/{ec}", f"{base}/enzymes/{ec}"):
            try:
                resp = requests.get(
                    path, headers=headers, timeout=ctx.config.http.timeout
                )
                if resp.status_code == 404:
                    last_error = f"404 for {path}"
                    continue
                resp.raise_for_status()
                payload = resp.json()
                break
            except (requests.RequestException, ValueError) as exc:
                last_error = f"{path}: {exc}"

        if payload is None:
            return PluginResult(status="error", error=last_error or "no BRENDA payload")

        rows = payload if isinstance(payload, list) else [payload]
        kinetics: list[KineticConstant] = []
        for row in rows:
            if not isinstance(row, dict):
                continue
            kcat = _float(row.get("kcat") or row.get("Kcat"))
            km = _float(row.get("km") or row.get("Km"))
            if kcat is None and km is None:
                continue
            kinetics.append(
                KineticConstant(
                    kcat=kcat,
                    kcat_unit=row.get("kcat_unit") or row.get("kcatUnit"),
                    km=km,
                    km_unit=row.get("km_unit") or row.get("kmUnit"),
                    ph=_float(row.get("ph") or row.get("pH")),
                    temperature=_float(row.get("temperature") or row.get("temp")),
                    substrate=row.get("substrate"),
                    organism=row.get("organism"),
                    reference=row.get("reference") or row.get("citation"),
                    source="brenda",
                    fetched_at=now,
                )
            )

        record.enzyme.kinetics.extend(kinetics)
        return PluginResult(
            status="ok",
            data={"kinetics_added": len(kinetics)},
            raw={"ec": ec, "n_rows": len(rows)},
        )
