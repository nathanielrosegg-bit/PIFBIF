"""PDBe source plugin.

Live API reality (verified 2026-12): the UniProt -> PDB mapping route
``/pdbe/api/mappings/uniprot/<acc>`` now answers 422 (it validates its path
as PDB ids); the working route is ``/pdbe/api/mappings/best_structures/<acc>``,
which returns the best experimental structure per chain with coverage,
experimental method and resolution. Rows are deduplicated per PDB id
(highest coverage kept) and capped at ``max_entries``.
"""

from __future__ import annotations

from typing import Any

from pifbif.http import HttpError
from pifbif.models import PdbEntry
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class PdbePlugin(BasePlugin):
    """Best experimental structures per chain (PDBe)."""

    name = "pdbe"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.pdbe"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.pdbe
        acc = record.accessions.uniprot
        url = f"{cfg.base_url}/mappings/best_structures/{acc}"
        try:
            payload = ctx.http.get_json(url)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no PDBe structures for {acc}")
            raise
        rows: list[dict[str, Any]] = list(payload.get(acc) or [])
        # Deduplicate per PDB id, keeping the highest-coverage chain row.
        by_id: dict[str, dict[str, Any]] = {}
        for row in rows:
            pdb_id = str(row.get("pdb_id") or "").upper()
            if not pdb_id:
                continue
            current = by_id.get(pdb_id)
            if current is None or (row.get("coverage") or 0) > (current.get("coverage") or 0):
                by_id[pdb_id] = row
        now = ctx.http.now()
        entries: list[PdbEntry] = []
        for pdb_id, row in list(by_id.items())[: cfg.max_entries]:
            entries.append(
                PdbEntry(
                    pdb_id=pdb_id,
                    database="pdbe",
                    experimental_method=row.get("experimental_method"),
                    resolution=row.get("resolution"),
                    coverage=row.get("coverage"),
                    chain_id=row.get("chain_id"),
                    unp_start=row.get("unp_start"),
                    unp_end=row.get("unp_end"),
                    url=f"https://www.ebi.ac.uk/pdbe/entry/pdb/{pdb_id.lower()}",
                    fetched_at=now,
                )
            )
        record.pdb_entries.extend(entries)
        return PluginResult(
            status="ok",
            data={"pdbe_best_structures": len(entries)},
            raw={"n_rows": len(rows)},
        )
