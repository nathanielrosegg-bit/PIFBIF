"""OpenAlex source plugin (literature + citation graph).

Live API reality (verified 2026-12): ``GET https://api.openalex.org/works?search=<query>``
is key-free; set ``PIFBIF_OPENALEX_MAILTO`` for the polite pool (higher rate
limits). The search text is the gene symbol or protein name; results carry
title, publication year, DOI, authorships and cited_by_count. References are
deduplicated against those already on the record.
"""

from __future__ import annotations

from typing import Any

from pifbif.http import HttpError
from pifbif.models import Reference
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


def _doi(work: dict[str, Any]) -> str | None:
    raw = work.get("doi") or ""
    if "doi.org/" in raw:
        return raw.split("doi.org/")[-1]
    return raw or None


def _journal(work: dict[str, Any]) -> str | None:
    loc = work.get("primary_location")
    if not isinstance(loc, dict):
        return None
    source = loc.get("source")
    if isinstance(source, dict):
        return source.get("display_name")
    return None


class OpenalexPlugin(BasePlugin):
    """Literature + citation counts from OpenAlex."""

    name = "openalex"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.openalex"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        rec = ctx.record
        return bool(rec is not None and (rec.gene.primary or rec.protein_name))

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.openalex
        q = record.gene.primary or record.protein_name
        if not q:
            return PluginResult(status="skipped", error="no gene symbol or protein name")
        params: dict[str, Any] = {"search": q, "per-page": cfg.max_references}
        if cfg.mailto:
            params["mailto"] = cfg.mailto
        url = f"{cfg.base_url}/works"
        try:
            payload = ctx.http.get_json(url, params=params)
        except HttpError as exc:
            if exc.status in (403, 404, 429):
                return PluginResult(status="skipped", error=f"OpenAlex returned {exc.status}")
            raise
        results = payload.get("results") or []
        now = ctx.http.now()
        existing_dois = {r.doi for r in record.references if r.doi}
        existing_titles = {(r.title or "").lower() for r in record.references if r.title}
        added = 0
        for work in results:
            if not isinstance(work, dict):
                continue
            doi = _doi(work)
            title = work.get("title")
            if (doi and doi in existing_dois) or (title and title.lower() in existing_titles):
                continue
            authors = [
                (a.get("author") or {}).get("display_name")
                for a in (work.get("authorships") or [])
                if isinstance(a, dict)
            ]
            authors = [a for a in authors if a]
            cited = work.get("cited_by_count")
            record.references.append(
                Reference(
                    doi=doi,
                    title=title,
                    authors=authors,
                    year=work.get("publication_year"),
                    journal=_journal(work),
                    citation=f"cited by {cited}" if isinstance(cited, int) else None,
                    source="openalex",
                    fetched_at=now,
                )
            )
            added += 1
            if added >= cfg.max_references:
                break
        return PluginResult(
            status="ok",
            data={"openalex_references_added": added},
            raw={"meta": payload.get("meta")},
        )
