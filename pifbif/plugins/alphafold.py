"""AlphaFold DB source plugin.

Live API reality (verified 2026-12): ``GET https://alphafold.ebi.ac.uk/api/prediction/<acc>``
returns a JSON list (one entry per predicted fragment; monomeric proteins have
a single entry) with model file URLs, pLDDT confidence fractions and the
version history. 404 = no prediction for this accession.
"""

from __future__ import annotations

from pifbif.http import HttpError
from pifbif.models import AlphaFoldPrediction
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class AlphaFoldPlugin(BasePlugin):
    """Predicted-structure metadata + confidence from AlphaFold DB."""

    name = "alphafold"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.alphafold"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.alphafold
        acc = record.accessions.uniprot
        url = f"{cfg.base_url}/prediction/{acc}"
        try:
            entries = ctx.http.get_json(url)
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no AlphaFold prediction for {acc}")
            raise
        if not entries:
            return PluginResult(status="skipped", error=f"empty AlphaFold response for {acc}")
        e = entries[0]
        now = ctx.http.now()
        record.alphafold = AlphaFoldPrediction(
            entry_id=e.get("entryId"),
            model_entity_id=e.get("modelEntityId"),
            version=e.get("latestVersion"),
            tool=e.get("toolUsed"),
            created=e.get("modelCreatedDate"),
            plddt_mean=e.get("globalMetricValue"),
            fraction_very_high=e.get("fractionPlddtVeryHigh"),
            fraction_confident=e.get("fractionPlddtConfident"),
            fraction_low=e.get("fractionPlddtLow"),
            fraction_very_low=e.get("fractionPlddtVeryLow"),
            gene=e.get("gene"),
            tax_id=e.get("taxId"),
            organism=e.get("organismScientificName"),
            reviewed=e.get("isUniProtReviewed"),
            is_complex=e.get("isComplex"),
            chain_id=e.get("chainId"),
            pdb_url=e.get("pdbUrl"),
            cif_url=e.get("cifUrl"),
            bcif_url=e.get("bcifUrl"),
            pae_image_url=e.get("paeImageUrl"),
            plddt_doc_url=e.get("plddtDocUrl"),
            pae_doc_url=e.get("paeDocUrl"),
            fetched_at=now,
        )
        return PluginResult(
            status="ok",
            data={
                "alphafold_entry": record.alphafold.entry_id,
                "plddt_mean": record.alphafold.plddt_mean,
            },
            raw={
                "n_entries": len(entries),
                "entry_id": e.get("entryId"),
                "version": e.get("latestVersion"),
            },
        )
