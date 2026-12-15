"""KEGG source plugin.

Live API reality (verified 2026-09): ``/find`` and ``/list/organism`` return
400, so organism codes come from a bundled taxon/name mapping. Working
endpoints: ``/list/<org>`` (gene list), ``/link/pathway/<org:gene>``,
``/get/<org:gene>`` (entry with ORTHOLOGY/PATHWAY/REACTION). KEGG requires
~1 request/second, so the plugin uses a dedicated throttled client.
"""

from __future__ import annotations

import copy
import re
from typing import Any

from pifbif.http import HttpClient
from pifbif.models import Pathway
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult

# Bundled KEGG organism codes (NCBI taxon id -> KEGG org).
KEGG_ORG_BY_TAXON: dict[int, str] = {
    9606: "hsa",    # Homo sapiens
    10090: "mmu",   # Mus musculus
    10116: "rno",   # Rattus norvegicus
    7227: "dme",    # Drosophila melanogaster
    4932: "sce",    # Saccharomyces cerevisiae
    562: "eco",     # Escherichia coli
    6239: "cel",    # Caenorhabditis elegans
    3702: "ath",    # Arabidopsis thaliana
    9031: "gga",    # Gallus gallus
    9913: "bta",    # Bos taurus
    9598: "ptr",    # Pan troglodytes
    7955: "dre",    # Danio rerio
    3995: "osa",    # Oryza sativa
}

KEGG_ORG_BY_NAME: dict[str, str] = {
    name.lower(): code for code, name in {
        "hsa": "Homo sapiens",
        "mmu": "Mus musculus",
        "rno": "Rattus norvegicus",
        "dme": "Drosophila melanogaster",
        "sce": "Saccharomyces cerevisiae",
        "eco": "Escherichia coli",
        "cel": "Caenorhabditis elegans",
        "ath": "Arabidopsis thaliana",
        "gga": "Gallus gallus",
        "bta": "Bos taurus",
        "ptr": "Pan troglodytes",
        "dre": "Danio rerio",
        "osa": "Oryza sativa",
    }.items()
}


def resolve_org_code(record) -> str | None:
    if record.organism.taxon_id and record.organism.taxon_id in KEGG_ORG_BY_TAXON:
        return KEGG_ORG_BY_TAXON[record.organism.taxon_id]
    name = (record.organism.scientific_name or "").strip()
    if name.lower() in KEGG_ORG_BY_NAME:
        return KEGG_ORG_BY_NAME[name.lower()]
    return None


def _kegg_client(ctx: PluginContext) -> HttpClient:
    """Dedicated client with KEGG's 1 req/s limit (shares the session)."""
    http_cfg = copy.copy(ctx.http.http_cfg)
    http_cfg.min_interval = 1.0
    client = HttpClient(ctx.config, session=ctx.http.session)
    client.http_cfg = http_cfg
    return client


def _parse_get(entry_text: str) -> dict[str, Any]:
    """Parse a KEGG /get flat file: EC, pathways [(id, name)], reactions."""
    ec = None
    pathways: list[tuple[str, str]] = []
    reactions: list[str] = []
    section = ""
    for line in entry_text.splitlines():
        if line[:1].isalpha() and not line[:1].islower():
            section = line.split()[0]
        if section == "ORTHOLOGY" and not ec:
            m = re.search(r"EC:([\d.]+)", line)
            if m:
                ec = m.group(1)
        elif section == "PATHWAY":
            m = re.match(r"\s*(\S+)\s+(\S.*)$", line)
            if m and m.group(1).startswith("path:"):
                pathways.append((m.group(1)[5:], m.group(2).strip()))
        elif section == "REACTION":
            m = re.match(r"\s*(R\d+)", line)
            if m:
                reactions.append(m.group(1))
    return {"ec": ec, "pathways": pathways, "reactions": reactions}


class KeggPlugin(BasePlugin):
    """KEGG pathway membership, EC/orthology, and reaction data."""

    name = "kegg"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.kegg"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return ctx.config.plugin_enabled("kegg")

    def run(self, record, ctx: PluginContext) -> PluginResult:
        org = resolve_org_code(record)
        if not org:
            return PluginResult(
                status="skipped",
                error=f"no KEGG organism code for {record.organism.scientific_name or 'unknown'}",
            )
        if not record.gene.primary:
            return PluginResult(status="skipped", error="no gene name to match in KEGG")

        client = _kegg_client(ctx)
        base = ctx.config.sources.kegg.base_url.rstrip("/")
        now = ctx.http.now()

        # 1. find the gene in the organism gene list
        gene_names = {record.gene.primary.lower(), *(s.lower() for s in record.gene.synonyms)}
        gene_id: str | None = None
        listing = client.get_text(f"{base}/list/{org}")
        for line in listing.splitlines():
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            kegg_id, names = parts[0], parts[1]
            if not kegg_id.startswith(org + ":"):
                continue
            tokens = {t.strip().lower() for t in names.split(",")}
            if tokens & gene_names:
                gene_id = kegg_id
                break
        if not gene_id:
            return PluginResult(
                status="error",
                error=f"gene {record.gene.primary!r} not found in KEGG {org}",
            )
        record.accessions.other["kegg"] = gene_id

        # 2. gene entry: EC + pathway names (+ reactions)
        entry_text = client.get_text(f"{base}/get/{gene_id}")
        parsed = _parse_get(entry_text)
        if parsed["ec"] and not record.enzyme.ec:
            record.enzyme.ec = parsed["ec"]
        if parsed["reactions"] and not record.enzyme.kegg_reaction:
            record.enzyme.kegg_reaction = parsed["reactions"][0]

        pathways: list[Pathway] = [
            Pathway(id=pid, name=pname, database="kegg", source="kegg", fetched_at=now)
            for pid, pname in parsed["pathways"]
        ]
        # 3. /link/pathway as a completeness fallback
        if not pathways:
            link_text = client.get_text(f"{base}/link/pathway/{gene_id}")
            for line in link_text.splitlines():
                parts = line.split("\t")
                if len(parts) == 2 and parts[1].startswith("path:"):
                    pathways.append(Pathway(id=parts[1][5:], database="kegg", source="kegg", fetched_at=now))
        record.pathways.extend(pathways)

        return PluginResult(
            status="ok",
            data={"kegg": gene_id, "pathways_added": len(pathways), "ec": parsed["ec"]},
            raw={"gene_id": gene_id, "entry": entry_text[:20000]},
        )
