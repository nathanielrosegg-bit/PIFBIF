"""NCBI Taxonomy source plugin (via E-utilities).

Enriches ``record.organism`` with rank + full lineage: ``efetch db=taxonomy
retmode=xml`` returns a TaxaSet whose ``LineageEx`` lists ancestor taxa
(rank + scientific name). Rate-limited through ``NcbiClient`` (3 req/s).
Toggleable via ``sources.taxonomy.enabled`` / ``--exclude taxonomy``.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET

from pifbif.ncbi import NcbiClient
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult

KINGDOM_RANKS = {"superkingdom", "kingdom"}


class TaxonomyPlugin(BasePlugin):
    """Lineage / rank enrichment from NCBI Taxonomy."""

    name = "taxonomy"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.taxonomy"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        rec = ctx.record
        if rec is None or not ctx.config.plugin_enabled("taxonomy"):
            return False
        return bool(rec.organism.taxon_id or rec.query.type == "organism")

    def run(self, record, ctx: PluginContext) -> PluginResult:
        taxon = record.organism.taxon_id
        if taxon is None and record.query.type == "organism":
            try:
                taxon = int(record.query.value)
            except ValueError:
                taxon = None
        if taxon is None:
            return PluginResult(status="skipped", error="no taxon id available")
        ncbi = NcbiClient(ctx.config)
        xml_text = ncbi.efetch("taxonomy", str(taxon), rettype="xml", retmode="xml")
        root = ET.fromstring(xml_text)
        taxon_el = root.find("Taxon")
        if taxon_el is None:
            return PluginResult(status="skipped", error=f"no taxonomy record for {taxon}")
        lineage: list[str] = []
        kingdom = None
        lineage_ex = taxon_el.find("LineageEx")
        if lineage_ex is not None:
            for t in lineage_ex.findall("Taxon"):
                name = t.findtext("ScientificName")
                rank = t.findtext("Rank")
                if name:
                    lineage.append(name)
                if rank in KINGDOM_RANKS and kingdom is None:
                    kingdom = name
        org = record.organism
        org.taxon_id = org.taxon_id or taxon
        org.scientific_name = org.scientific_name or taxon_el.findtext("ScientificName")
        org.rank = org.rank or taxon_el.findtext("Rank")
        if lineage:
            org.lineage = lineage
        if kingdom and not org.kingdom:
            org.kingdom = kingdom
        return PluginResult(
            status="ok",
            data={"taxonomy_lineage": len(lineage), "taxon_id": taxon},
            raw={"taxon": taxon, "rank": org.rank},
        )
