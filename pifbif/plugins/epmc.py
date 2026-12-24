"""Europe PMC source plugin.

Live API reality (verified 2026-12): ``GET
https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="<acc>"&format=json``
matches articles mentioning the accession (falling back to the gene symbol).
References are deduplicated against those already on the record (the UniProt
anchor fetches UniProt literature), so Europe PMC adds the remainder.
"""

from __future__ import annotations

from typing import Any

from pifbif.http import HttpError
from pifbif.models import Reference
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


def _journal(item: dict[str, Any]) -> str | None:
    for key in ("journalTitle", "fullJournalTitle"):
        if item.get(key):
            return str(item[key])
    info = item.get("journalInfo")
    if isinstance(info, dict):
        journal = info.get("journal")
        if isinstance(journal, dict) and journal.get("title"):
            return str(journal["title"])
    return None


class EpmcPlugin(BasePlugin):
    """Literature references from Europe PMC."""

    name = "epmc"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.epmc"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        rec = ctx.record
        return bool(rec is not None and (rec.accessions.uniprot or rec.gene.primary))

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.epmc
        q = record.accessions.uniprot or record.gene.primary
        if not q:
            return PluginResult(status="skipped", error="no accession or gene symbol")
        url = f"{cfg.base_url}/search"
        params = {"query": f'"{q}"', "format": "json", "pageSize": cfg.max_references}
        try:
            payload = ctx.http.get_json(url, params=params)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error="Europe PMC search failed")
            raise
        results = (payload.get("resultList") or {}).get("result") or []
        now = ctx.http.now()
        existing_pairs = {(r.pmid, r.doi) for r in record.references}
        existing_titles = {(r.title or "").lower() for r in record.references if r.title}
        added = 0
        for item in results:
            if not isinstance(item, dict):
                continue
            pmid = str(item["pmid"]) if item.get("pmid") else None
            doi = item.get("doi")
            title = item.get("title")
            if (pmid, doi) in existing_pairs or (title and title.lower() in existing_titles):
                continue
            existing_pairs.add((pmid, doi))
            if title:
                existing_titles.add(title.lower())
            year = item.get("pubYear")
            record.references.append(
                Reference(
                    pmid=pmid,
                    doi=doi,
                    title=title,
                    authors=[
                        a.strip() for a in (item.get("authorString") or "").split(",") if a.strip()
                    ],
                    year=int(year) if str(year or "").isdigit() else None,
                    journal=_journal(item),
                    source="epmc",
                    fetched_at=now,
                )
            )
            added += 1
            if added >= cfg.max_references:
                break
        hits = payload.get("hitCount")
        return PluginResult(
            status="ok",
            data={"epmc_references_added": added, "epmc_hits": hits},
            raw={"hitCount": hits},
        )
