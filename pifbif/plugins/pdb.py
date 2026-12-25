"""RCSB PDB source plugin.

Live API reality (verified 2026-12): the UniProt -> PDB mapping goes through
the RCSB search API (``POST /rcsbsearch/v2/query`` on the attribute
``rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession``);
per-entry data (title, experimental method, resolution, bound ligands,
release date) comes from ``GET https://data.rcsb.org/rest/v1/core/entry/<id>``.
"""

from __future__ import annotations

import json
from typing import Any

from pifbif.http import HttpError
from pifbif.models import PdbEntry
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult

QUERY_ATTR = (
    "rcsb_polymer_entity_container_identifiers"
    ".reference_sequence_identifiers.database_accession"
)


def search_pdb(ctx: PluginContext, acc: str, rows: int) -> tuple[int, list[dict[str, Any]]]:
    """Return (total_count, result_set) for the UniProt accession."""
    cfg = ctx.config.sources.pdb
    body = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": QUERY_ATTR,
                "operator": "exact_match",
                "value": acc,
            },
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows}},
    }
    raw = ctx.http.post_json(cfg.search_url, body)
    # RCSB answers HTTP 204 No Content with an EMPTY body when the query
    # matches zero entries; json.loads(b"") would raise JSONDecodeError.
    # Treat it exactly like a valid {"total_count": 0} response.
    if not raw or not raw.strip():
        return 0, []
    payload = json.loads(raw)
    return int(payload.get("total_count") or 0), list(payload.get("result_set") or [])


def entry_summary(ctx: PluginContext, pdb_id: str, now) -> PdbEntry:
    """Fetch one RCSB entry's core data; degrade gracefully on failure."""
    cfg = ctx.config.sources.pdb
    info: dict[str, Any] = {}
    try:
        info = ctx.http.get_json(f"{cfg.entry_url}/{pdb_id}")
    except HttpError:
        pass  # search hit without retrievable entry data: keep the id
    struct = info.get("struct") or {}
    entry_info = info.get("rcsb_entry_info") or {}
    acc_info = info.get("rcsb_accession_info") or {}
    res = entry_info.get("resolution_combined")
    if isinstance(res, list) and res:
        resolution = res[0]
    elif isinstance(res, (int, float)):
        resolution = res
    else:
        resolution = None
    ligands = entry_info.get("nonpolymer_bound_components") or []
    return PdbEntry(
        pdb_id=pdb_id,
        database="rcsb",
        title=struct.get("title"),
        experimental_method=entry_info.get("experimental_method"),
        resolution=resolution,
        release_date=acc_info.get("initial_release_date"),
        deposition_date=acc_info.get("deposit_date"),
        ligands=[str(x) for x in ligands],
        url=f"https://www.rcsb.org/structure/{pdb_id}",
        fetched_at=now,
    )


class PdbPlugin(BasePlugin):
    """Experimental structures linked to the protein (RCSB PDB)."""

    name = "pdb"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.pdb"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.pdb
        acc = record.accessions.uniprot
        try:
            total, result_set = search_pdb(ctx, acc, cfg.max_entries)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no RCSB results for {acc}")
            raise
        now = ctx.http.now()
        entries: list[PdbEntry] = []
        for hit in result_set[: cfg.max_entries]:
            pdb_id = str(hit.get("identifier") or "").upper()
            if not pdb_id:
                continue
            entries.append(entry_summary(ctx, pdb_id, now))
        record.pdb_entries.extend(entries)
        return PluginResult(
            status="ok",
            data={"pdb_total": total, "pdb_fetched": len(entries)},
            raw={"total_count": total, "ids": [e.pdb_id for e in entries]},
        )
