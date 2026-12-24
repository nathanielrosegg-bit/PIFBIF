"""ChEMBL source plugin (drug targets + mechanisms).

Live API reality (verified 2026-12): targets by UniProt accession via
``/chembl/api/data/target.json?target_components__accession=<acc>``; per-target
mechanisms (drug molecules, max phase, mechanism of action, PubMed refs) via
``/chembl/api/data/mechanism.json?target_chembl_id=<id>``.
"""

from __future__ import annotations

from typing import Any

from pifbif.http import HttpError
from pifbif.models import DrugMechanism, DrugTarget
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult


class ChembPlugin(BasePlugin):
    """Drug targets + mechanism-of-action data (ChEMBL)."""

    name = "chembl"
    version = "0.1.0"
    kind = PluginKind.SOURCE
    module = "pifbif.plugins.chembl"
    default = True

    def enabled(self, ctx: PluginContext) -> bool:
        return bool(ctx.record is not None and ctx.record.accessions.uniprot)

    @staticmethod
    def _mechanisms(ctx: PluginContext, target_chembl_id: str, limit: int) -> list[DrugMechanism]:
        cfg = ctx.config.sources.chembl
        try:
            payload = ctx.http.get_json(
                f"{cfg.base_url}/mechanism.json",
                params={"target_chembl_id": target_chembl_id, "limit": limit},
            )
        except HttpError:
            return []
        mechanisms: list[DrugMechanism] = []
        for m in payload.get("mechanisms") or []:
            refs = [
                str(r.get("ref_id"))
                for r in (m.get("mechanism_refs") or [])
                if isinstance(r, dict) and r.get("ref_type") == "PubMed" and r.get("ref_id")
            ]
            mechanisms.append(
                DrugMechanism(
                    molecule_chembl_id=m.get("molecule_chembl_id"),
                    max_phase=m.get("max_phase"),
                    mechanism_of_action=m.get("mechanism_of_action"),
                    action_type=m.get("action_type"),
                    pubmed_refs=refs,
                )
            )
        return mechanisms

    def run(self, record, ctx: PluginContext) -> PluginResult:
        cfg = ctx.config.sources.chembl
        acc = record.accessions.uniprot
        try:
            payload = ctx.http.get_json(
                f"{cfg.base_url}/target.json",
                params={"target_components__accession": acc, "limit": cfg.max_targets},
            )
        except HttpError as exc:
            if exc.status == 404:
                return PluginResult(status="skipped", error=f"no ChEMBL targets for {acc}")
            raise
        targets: list[dict[str, Any]] = payload.get("targets") or []
        now = ctx.http.now()
        drug_targets: list[DrugTarget] = []
        for t in targets:
            comps = t.get("target_components") or [{}]
            drug_targets.append(
                DrugTarget(
                    chembl_id=t.get("target_chembl_id"),
                    name=t.get("pref_name"),
                    target_type=t.get("target_type") or comps[0].get("relationship"),
                    organism=t.get("organism"),
                    mechanisms=self._mechanisms(
                        ctx, str(t.get("target_chembl_id") or ""), cfg.max_mechanisms
                    ),
                    fetched_at=now,
                )
            )
        record.drug_targets.extend(drug_targets)
        total = (payload.get("page_meta") or {}).get("total_count")
        return PluginResult(
            status="ok",
            data={"chembl_targets": len(drug_targets), "chembl_total": total},
            raw={"total_count": total},
        )
