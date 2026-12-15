"""benchmark_chain — benchmark orchestrator (in-process).

The single step of the batch pipeline ``pipeline_benchmark``. Operates on the
whole record batch (``ctx.records``); each record's ``flags["benchmark"]``
describes one benchmark entry:

* **bm5** track — a BM5 docking complex. First each monomer is predicted from
  sequence with BOLTZ2 and scored against its ground-truth *unbound* PDB
  (C-alpha RMSD + TM-score). Then PPLM-Contact runs on the experimental
  unbound monomers, followed by HADDOCK3 under up to three conditions
  (``blind``, ``restrained`` = PPLM-Contact restraints, ``oracle`` = BM5
  true-interface ``ambig.tbl``), scoring each against the bound reference
  via HADDOCK3 ``caprieval`` (DockQ / iRMSD / lRMSD / Fnat). The predicted
  interface contacts are also scored against the experimental
  ``target.contacts5`` (F1 at top L, L/2, L/5, L/10).
* **effector** track — a fungal plant-pathogen effector pair (sequences only,
  the production target system). A PPLM PPI scan is run over all effector
  pairs and every score is recorded in the manifest; each qualifying pair
  is then docked (BOLTZ2 monomers, PPLM-Contact, HADDOCK3 restrained). When
  the optional ``ppi_threshold`` setting is set, pairs at/below it are
  skipped instead (recorded with their score). No ground-truth reference
  (characterization outputs: PPI score, contacts, models).

Per-stage subprocess output is written to
``cache/work/batch_<batch_id>/benchmark/logs/<entry>/<stage>.log`` so every
step is findable afterward. The final manifest + summary go to
``exports/<batch_id>/benchmark/``.

Per-entry failures are isolated (recorded in the manifest, run continues). The
run is resumable: BOLTZ2 reuses existing models, PPLM-Contact is idempotent,
and a HADDOCK3 condition is skipped when its scores (BM5) or top models
(effector) already exist.

Settings (``ctx.settings``; --set > pipeline step > .pifbif.yaml > defaults):
  n_gpus / gpu_ids        PPI batch GPU workers / ids
  boltz_devices / boltz_gpu / recycling_steps   BOLTZ2
  contact_n_cpu / contact_gpu_id                PPLM-Contact (cpu default)
  ncores / sampling / nemsteps / kncs / top_clusters / top_models
                                HADDOCK3 (benchmark-reduced defaults)
  contact_prob_cutoff / max_restraints          contact-restraint filtering
  bm5_conditions    ("blind,restrained,oracle")  BM5 docking conditions
  effector_conditions ("restrained")            effector docking conditions
  ppi_threshold (None) optional effector PPI gate: when set, dock only pairs
                        with score > threshold; None = dock every pair
   export_every (25)            rebuild manifest.json + summary.md every N
                        entries (or every export_every_minutes, whichever
                        comes first); each entry is also appended to
                        manifest.jsonl immediately
   export_every_minutes (10)    time-based export throttle (minutes)
   msa_precompute ("true")      fill the per-protein MSA cache (HHblits)
                        before any BOLTZ2 / contact run (1.5)
   precompute_n_cpu / precompute_parallel
                        cores per HHblits search / parallel searches
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import time
from datetime import UTC, datetime
from pathlib import Path

from pifbif import benchmark, fleet, msa_cache, msa_precompute, reuse
from pifbif.models import ProteinRecord, ProvenanceEntry
from pifbif.plugins.base import PluginContext, PluginKind, PluginResult
from pifbif.plugins.heavy_base import (
    _H3_KEYS,
    PLUGINS_ROOT,
    PPLM_ROOT,
    HeavyChainBase,
)

log = logging.getLogger("pifbif.benchmark_chain")


class BenchmarkChainPlugin(HeavyChainBase):
    name = "benchmark_chain"
    version = "0.1.0"
    kind = PluginKind.HEAVY
    requires_gpu = True
    default = False
    module = "pifbif.plugins.benchmark_chain"

    DEFAULTS = {
        "n_gpus": 2,
        "gpu_ids": "0,1",
        # Bound the batch-level PPI scan so a stuck GPU job fails the run
        # instead of hanging the whole batch forever (0 = no timeout).
        "ppi_scan_timeout": 14400,
        "boltz_devices": 1,
        "boltz_gpu": "auto",
        "recycling_steps": 3,
        "contact_n_cpu": 4,
        # CPU forward (the GPU forward peaks at ~30 GiB; shared GPUs cannot
        # reliably free it). "auto" / int pins a GPU instead.
        "contact_gpu_id": "cpu",
        # Benchmark-reduced HADDOCK3 settings (fit the schedule).
        "ncores": 8,
        "sampling": 50,
        "nemsteps": 50,
        "kncs": 1.0,
        "top_clusters": 1000,
        "top_models": 10,
        # gdock seed (see the haddock3 adapter.yaml for the rationale:
        # HADDOCK3's own default 42 scored 0/49 DockQ > 0.23 vs 24/98 for
        # seed 1 on the same system). Recorded per entry in the manifest.
        "seed": 1,
        # Optional best-of-N: a comma-separated list of seeds; each docking
        # condition then runs once per seed (separate workdirs) and the
        # results are merged (BM5: best caprieval score across seeds;
        # effector: union of per-seed top models). None = single `seed`.
        "seeds": None,
        # Low cutoff so the "restrained" condition actually uses PPLM-Contact
        # restraints (the production 0.5 often yields zero for weak pairs).
        "contact_prob_cutoff": 0.05,
        "max_restraints": 20,
        "bm5_conditions": "blind,restrained,oracle",
        "effector_conditions": "restrained",
        # Optional effector PPI gate: None = dock every pair (default);
        # set e.g. 0.8 to dock only pairs with PPI score strictly above it
        # (the rest are recorded in the manifest as skipped).
        "ppi_threshold": None,
        # Incremental-export throttling: manifest.json + summary.md are
        # rebuilt every export_every entries or every export_every_minutes
        # (whichever comes first); every entry is additionally appended to
        # manifest.jsonl immediately (crash-safe incremental log).
        "export_every": 25,
        "export_every_minutes": 10,
        # MSA precompute pass (1.5): fill the per-protein MSA cache before
        # any BOLTZ2 / contact run so the whole run is MSA-consistent.
        # Needs a staged UniRef30 (uniref30 setting) to be fast.
        "msa_precompute": "true",
        "precompute_n_cpu": 8,
        "precompute_parallel": 4,
        # Cap the precompute core budget (parallel × n_cpu) so a serial pass
        # does not grab the whole node (default 4×8 = 32 cores is too much).
        "precompute_max_cores": 16,
        # Seconds per HHblits search (0 = no timeout); a stuck search fails
        # the label instead of hanging the whole pass / fleet item.
        "precompute_timeout": 3600.0,
        # Fleet (3.7): dispatch the per-pair stages (BOLTZ2 / PPLM-Contact /
        # HADDOCK3) as fleet items across the workers in the `fleet:`
        # section of .pifbif.yaml. Off by default (serial path).
        "use_fleet": "false",
    }

    # ------------------------------------------------------------------
    # scoring helpers (benchmark-specific)
    # ------------------------------------------------------------------

    @staticmethod
    def _read_capri(workdir: Path, capri_files: list[Path] | None = None) -> list[dict]:
        """Read ``capri_ss.tsv`` from a HADDOCK3 run; return per-model rows.

        ``capri_files`` (worker-computed, e.g. from io.json outputs) is
        preferred over globbing — a directory listing on a different
        machine can be stale (Lustre lazystatfs).
        """
        if capri_files is None:
            capri_files = sorted(
                (workdir / "output" / "haddock3_run").glob("*/capri_ss.tsv"))
        if not capri_files:
            return []
        rows: list[dict] = []
        header: list[str] | None = None
        with capri_files[-1].open() as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line.strip():
                    continue
                parts = line.split("\t")
                if header is None:
                    header = parts
                    continue
                if len(parts) != len(header):
                    continue
                rows.append(dict(zip(header, parts)))
        return rows

    @staticmethod
    def _summarize_capri(rows: list[dict]) -> dict | None:
        """Summarize capri_ss.tsv rows (best DockQ/iRMSD/lRMSD/Fnat, top-10)."""
        if not rows:
            return None

        def col(row: dict, *names: str):
            for n in names:
                for k, v in row.items():
                    if k.strip().lower() == n.lower():
                        return v
            return None

        def f(x):
            try:
                return float(x)
            except (TypeError, ValueError):
                return None

        dockqs = [v for v in (f(col(r, "dockq")) for r in rows) if v is not None]
        irmsds = [v for v in (f(col(r, "irmsd")) for r in rows) if v is not None]
        lrmsds = [v for v in (f(col(r, "lrmsd")) for r in rows) if v is not None]
        fnats = [v for v in (f(col(r, "fnat")) for r in rows) if v is not None]
        top10 = sorted(dockqs, reverse=True)[:10]
        return {
            "n_models": len(rows),
            "best_dockq": max(dockqs) if dockqs else None,
            "best_irmsd": min(irmsds) if irmsds else None,
            "best_lrmsd": min(lrmsds) if lrmsds else None,
            "best_fnat": max(fnats) if fnats else None,
            "top10_success": any(d > 0.23 for d in top10),
        }

    @staticmethod
    def _score_contacts(contact_txt: Path, contacts5: Path) -> dict | None:
        """Score predicted interface contacts vs the experimental interface.

        ``contacts5`` rows: ``resA chainA atomA resB chainB atomB dist``.
        PPLM-Contact rows: ``Rank ResIdx1 ResType1 ResIdx2 ResType2 Prob`` with
        ``ResIdx`` like ``123:A``. Returns F1/precision/recall at top L, L/2,
        L/5, L/10 (L = number of native residue pairs).
        """
        native: set[tuple[str, str, str, str]] = set()
        with contacts5.open() as fh:
            for line in fh:
                parts = line.split()
                if len(parts) < 6:
                    continue
                res_a, chain_a, _a, res_b, chain_b, _b = parts[:6]
                native.add((res_a, chain_a, res_b, chain_b))
        predicted: list[tuple[str, str, str, str]] = []
        with contact_txt.open() as fh:
            for line in fh:
                parts = line.split()
                if len(parts) < 6 or parts[0] == "Rank":
                    continue
                r1, c1 = parts[1].rsplit(":", 1)
                r2, c2 = parts[3].rsplit(":", 1)
                predicted.append((r1, c1, r2, c2))
        L = len(native)
        if L == 0:
            return None
        out: dict = {"n_native": L, "n_predicted": len(predicted)}
        for name, k in (("top_L", L), ("top_L2", max(1, L // 2)),
                        ("top_L5", max(1, L // 5)), ("top_L10", max(1, L // 10))):
            topk = predicted[:k]
            tp = sum(1 for p in topk if p in native)
            precision = tp / len(topk) if topk else 0.0
            recall = tp / L
            f1 = (2 * precision * recall / (precision + recall)
                  if (precision + recall) else 0.0)
            out[name] = {"tp": tp, "precision": round(precision, 4),
                         "recall": round(recall, 4), "f1": round(f1, 4)}
        return out

    # ------------------------------------------------------------------
    # per-entry flows
    # ------------------------------------------------------------------

    def _bm5_monomer_prediction(self, ctx: PluginContext, entry: dict,
                                entry_id: str, entry_dir: Path,
                                settings: dict, logs: Path) -> dict:
        """Predict both monomers with BOLTZ2 (sequence from the unbound PDBs)
        and score each prediction against its ground-truth unbound PDB
        (C-alpha RMSD + TM-score). Per-monomer failures are isolated."""
        out: dict = {}
        for side in ("receptor", "ligand"):
            pdb_path = Path(entry[side])
            mon_dir = entry_dir / f"boltz_monomer_{side[0]}"
            score_file = mon_dir / "score.json"
            try:
                seq = benchmark.extract_seq_from_pdb(pdb_path)
                if not seq:
                    raise RuntimeError(
                        f"{side}: no standard-20 sequence in {pdb_path.name}")
                if score_file.exists():
                    prev = json.loads(score_file.read_text())
                    # A score computed with msa: empty is stale once a
                    # cached MSA is available (1.5): recompute.
                    if prev.get("msa") not in (None, "empty") \
                            or self._msa_for(ctx, seq, settings) is None:
                        ctx.log.info("benchmark_chain [%s]: reusing monomer score %s",
                                     entry_id, side)
                        out[side] = prev
                        continue
                    ctx.log.info(
                        "benchmark_chain [%s]: re-scoring %s "
                        "(cached MSA now available)", entry_id, side)
                model, msa_source, _ = self._boltz(ctx, seq, mon_dir, settings,
                                                   f"boltz_monomer_{side[0]}[{entry_id}]",
                                                   log_path=logs / f"boltz_{side[0]}.log")
                metrics = benchmark.score_structure(model, pdb_path)
                metrics["model"] = str(model)
                metrics["reference"] = str(pdb_path)
                metrics["sequence_length"] = len(seq)
                metrics["msa"] = msa_source
                tmp = score_file.with_name(score_file.name + ".tmp")
                tmp.write_text(json.dumps(metrics, indent=2))
                os.replace(tmp, score_file)
                out[side] = metrics
            except Exception as exc:
                out[side] = {"error": str(exc)}
        return out

    def _run_bm5_entry(self, ctx: PluginContext, entry: dict, entry_id: str,
                       settings: dict, work_root: Path, logs_root: Path) -> dict:
        entry_dir = work_root / "entries" / entry_id
        logs = logs_root / entry_id
        logs.mkdir(parents=True, exist_ok=True)
        receptor = Path(entry["receptor"])
        ligand = Path(entry["ligand"])
        reference = Path(entry["reference"])
        ambig = Path(entry["ambig"])
        contacts5 = Path(entry["contacts5"])

        result: dict = {
            "entry": entry_id, "track": entry.get("track", "bm5"),
            "pdb": entry["pdb"],
            "i_rmsd": entry.get("i_rmsd"), "status": "ok", "error": None,
            "stages": {}, "docking": {}, "contact_score": None,
            "monomer_prediction": None, "durations": {},
        }

        # Stage 1: BOLTZ2 monomer prediction + scoring vs ground truth.
        result["monomer_prediction"] = self._bm5_monomer_prediction(
            ctx, entry, entry_id, entry_dir, settings, logs)
        for side in ("receptor", "ligand"):
            result["durations"][f"boltz_{side[0]}"] = self._stage_duration(
                entry_dir / f"boltz_monomer_{side[0]}")

        # Stage 2: contact (PPLM-Contact on the unbound monomers).
        contact_dir = entry_dir / "contact"
        contact_txt = contact_dir / f"{contact_dir.name}.pred_contact.txt"
        if contact_txt.exists() and reuse.is_complete(contact_dir):
            ctx.log.info("benchmark_chain [%s]: reusing contact %s",
                         entry_id, contact_txt.name)
        else:
            contact_txt = self._contact(ctx, receptor, ligand, contact_dir,
                                        settings, log_path=logs / "contact.log")
        result["stages"]["contact"] = str(contact_txt)
        result["durations"]["contact"] = self._stage_duration(contact_dir)

        # Stage 3: docking (blind / restrained / oracle), scored by caprieval.
        # Best-of-N (4.1): when `seeds` is set, each condition runs once per
        # seed (separate workdirs) and the caprieval rows are merged, so the
        # reported score is the best across seeds.
        conditions = [c.strip() for c in str(settings["bm5_conditions"]).split(",")
                      if c.strip()]
        seeds = self._haddock3_seeds(settings)
        result["haddock3_seeds"] = seeds
        for cond in conditions:
            if cond == "blind":
                restraints, restraints_tbl = None, None
            elif cond == "restrained":
                restraints, restraints_tbl = contact_txt, None
            elif cond == "oracle":
                restraints, restraints_tbl = None, ambig
            else:
                raise ValueError(f"unknown BM5 condition {cond!r}")
            rows_all: list[dict] = []
            errors: list[str] = []
            for seed, cond_dir in zip(
                    seeds, self._cond_dirs(work_root, entry_id, cond, seeds)):
                existing = self._read_capri(cond_dir)
                if existing and reuse.is_complete(cond_dir):
                    ctx.log.info(
                        "benchmark_chain [%s]: reusing %s (seed %s) caprieval scores",
                        entry_id, cond, seed)
                    rows_all.extend(existing)
                    result["durations"][f"haddock3_{cond}_s{seed}"] = \
                        self._stage_duration(cond_dir)
                    continue
                try:
                    self._haddock3(ctx, receptor, ligand, restraints, cond_dir,
                                   settings, reference=reference,
                                   restraints_tbl=restraints_tbl)
                    self._copy_haddock3_log(cond_dir, logs / f"haddock3_{cond}.log")
                    capri = self._read_capri(cond_dir)
                    if not capri:
                        raise RuntimeError(f"{cond}: no capri_ss.tsv under {cond_dir}")
                    reuse.write_done(cond_dir, sorted(
                        (cond_dir / "output" / "haddock3_run").glob("*/capri_ss.tsv")))
                    rows_all.extend(capri)
                except Exception as exc:
                    # Per-condition isolation: a failed condition (e.g. blind
                    # docking that finds no interface at low sampling) is
                    # recorded, and the remaining conditions still run.
                    ctx.log.error(
                        "benchmark_chain [%s] %s (seed %s) docking failed: %s",
                        entry_id, cond, seed, exc)
                    errors.append(f"seed {seed}: {exc}")
                result["durations"][f"haddock3_{cond}_s{seed}"] = \
                    self._stage_duration(cond_dir)
            if rows_all:
                summary = self._summarize_capri(rows_all)
                if errors:
                    summary["seeds_failed"] = len(errors)
                result["docking"][cond] = summary
            else:
                result["docking"][cond] = {"error": "; ".join(errors)}

        # Stage 3: contact scoring (predicted vs experimental interface).
        result["contact_score"] = self._score_contacts(contact_txt, contacts5)
        return result

    def _run_effector_entry(self, ctx: PluginContext, entry: dict, entry_id: str,
                            settings: dict, work_root: Path, logs_root: Path,
                            ppi_scores: dict) -> dict:
        entry_dir = work_root / "entries" / entry_id
        logs = logs_root / entry_id
        logs.mkdir(parents=True, exist_ok=True)
        a, b = entry["a"], entry["b"]
        pair_key = f"{a['uniprot']}__{b['uniprot']}"

        result: dict = {
            "entry": entry_id, "track": "effector",
            "organism": entry.get("organism"),
            "a": a["name"], "b": b["name"],
            "ppi_score": ppi_scores.get(pair_key),
            "status": "ok", "error": None,
            "stages": {}, "docking": {}, "durations": {},
        }

        # Optional PPI gate (OFF by default): when ``ppi_threshold`` is set,
        # pairs at/below it are skipped (no BOLTZ2 / contact / docking); the
        # score is still recorded in the manifest. None = dock every pair.
        threshold = settings.get("ppi_threshold")
        score = result["ppi_score"]
        if threshold is not None and (score is None or score <= float(threshold)):
            ctx.log.info(
                "benchmark_chain [%s]: PPI score %s <= %s; skipping",
                entry_id, f"{score:.4f}" if score is not None else "n/a",
                threshold)
            result["status"] = "skipped"
            result["skip_reason"] = "ppi_below_threshold"
            return result

        # Stage 1: BOLTZ2 monomers (cached-MSA aware, 1.5). If a monomer is
        # recomputed (a cached MSA became available), the contact/docking
        # dirs derived from it are stale and are removed (they re-run below).
        conditions = [c.strip() for c in str(settings["effector_conditions"]).split(",")
                      if c.strip()]
        invalidate = (entry_dir / "contact",) + tuple(
            work_root / "haddock3" / f"{entry_id}_{c}" for c in conditions)
        mon_a, msa_a, _ = self._boltz(ctx, a["sequence"], entry_dir / "boltz_monomer_a",
                                      settings, f"boltz_monomer_a[{entry_id}]",
                                      log_path=logs / "boltz_a.log",
                                      invalidate=invalidate)
        mon_b, msa_b, _ = self._boltz(ctx, b["sequence"], entry_dir / "boltz_monomer_b",
                                      settings, f"boltz_monomer_b[{entry_id}]",
                                      log_path=logs / "boltz_b.log",
                                      invalidate=invalidate)
        result["stages"]["monomer_a"] = str(mon_a)
        result["stages"]["monomer_b"] = str(mon_b)
        result["msa_source"] = {"a": msa_a, "b": msa_b}
        result["durations"]["boltz_a"] = self._stage_duration(
            entry_dir / "boltz_monomer_a")
        result["durations"]["boltz_b"] = self._stage_duration(
            entry_dir / "boltz_monomer_b")

        # Stage 2: contact.
        contact_dir = entry_dir / "contact"
        contact_txt = contact_dir / f"{contact_dir.name}.pred_contact.txt"
        if contact_txt.exists() and reuse.is_complete(contact_dir):
            ctx.log.info("benchmark_chain [%s]: reusing contact %s",
                         entry_id, contact_txt.name)
        else:
            contact_txt = self._contact(ctx, mon_a, mon_b, contact_dir,
                                        settings, log_path=logs / "contact.log")
        result["stages"]["contact"] = str(contact_txt)
        result["durations"]["contact"] = self._stage_duration(contact_dir)

        # Stage 3: docking (no reference -> no caprieval; collect top models).
        # Best-of-N (4.1): when `seeds` is set, each condition runs once per
        # seed and the per-seed top models are merged (union, first 3).
        seeds = self._haddock3_seeds(settings)
        result["haddock3_seeds"] = seeds
        for cond in conditions:
            if cond == "restrained":
                restraints, restraints_tbl = contact_txt, None
            elif cond == "blind":
                restraints, restraints_tbl = None, None
            else:
                raise ValueError(f"unknown effector condition {cond!r}")
            models_all: list[Path] = []
            errors: list[str] = []
            for seed, cond_dir in zip(
                    seeds, self._cond_dirs(work_root, entry_id, cond, seeds)):
                if (self._top_models(self._haddock3_run_dir(cond_dir), n=1)
                        and reuse.is_complete(cond_dir)):
                    ctx.log.info("benchmark_chain [%s]: reusing %s (seed %s) models",
                                 entry_id, cond, seed)
                    models_all.extend(
                        self._top_models(self._haddock3_run_dir(cond_dir), n=3))
                    result["durations"][f"haddock3_{cond}_s{seed}"] = \
                        self._stage_duration(cond_dir)
                    continue
                try:
                    self._haddock3(ctx, mon_a, mon_b, restraints, cond_dir, settings,
                                   reference=None, restraints_tbl=restraints_tbl)
                    self._copy_haddock3_log(cond_dir, logs / f"haddock3_{cond}.log")
                    models = self._top_models(self._haddock3_run_dir(cond_dir), n=3)
                    if not models:
                        raise RuntimeError(f"{cond}: no top models under {cond_dir}")
                    reuse.write_done(cond_dir, models)
                    models_all.extend(models)
                except Exception as exc:
                    # Per-condition isolation (same policy as the BM5 track).
                    ctx.log.error(
                        "benchmark_chain [%s] %s (seed %s) docking failed: %s",
                        entry_id, cond, seed, exc)
                    errors.append(f"seed {seed}: {exc}")
                result["durations"][f"haddock3_{cond}_s{seed}"] = \
                    self._stage_duration(cond_dir)
            merged: list[Path] = []
            for m in models_all:
                if m not in merged:
                    merged.append(m)
            if merged:
                result["docking"][cond] = [str(m) for m in merged[:3]]
            else:
                result["docking"][cond] = {"error": "; ".join(errors)}
        return result

    # ------------------------------------------------------------------
    # fleet path (3.7): prepare -> dispatch -> finalize
    # ------------------------------------------------------------------

    def _fleet_config(self, ctx: PluginContext, settings: dict) -> fleet.FleetConfig | None:
        """The fleet config when fleet mode is on (use_fleet + workers)."""
        fcfg = fleet.FleetConfig.from_user_settings(ctx.config.user_settings)
        if not fcfg.enabled:
            return None
        if str(settings.get("use_fleet", "false")).strip().lower() \
                not in ("1", "true", "yes", "on"):
            return None
        return fcfg

    @staticmethod
    def _haddock3_seeds(settings: dict) -> list[int]:
        """The gdock seeds for one docking condition (best-of-N, 4.1)."""
        raw = settings.get("seeds")
        if raw:
            seeds = [int(s) for s in str(raw).split(",") if s.strip()]
            if seeds:
                return seeds
        return [int(settings["seed"])]

    @staticmethod
    def _cond_dirs(work_root: Path, entry_id: str, cond: str,
                   seeds: list[int]) -> list[Path]:
        """HADDOCK3 workdirs for one condition (one per seed; the single-seed
        dir name is unchanged, so pre-4.1 runs keep their reuse)."""
        if len(seeds) == 1:
            return [work_root / "haddock3" / f"{entry_id}_{cond}"]
        return [work_root / "haddock3" / f"{entry_id}_{cond}_s{s}"
                for s in seeds]

    @staticmethod
    def _cond_item_id(entry_id: str, cond: str, seed: int,
                      n_seeds: int) -> str:
        if n_seeds == 1:
            return f"{entry_id}_haddock3_{cond}"
        return f"{entry_id}_haddock3_{cond}_s{seed}"

    def _run_entries_fleet(self, ctx: PluginContext,
                           bm5_entries: list[tuple[ProteinRecord, dict]],
                           effector_entries: list[tuple[ProteinRecord, dict]],
                           ppi_scores: dict, settings: dict,
                           work_root: Path, logs_root: Path,
                           fcfg: fleet.FleetConfig) -> list[tuple[ProteinRecord, dict]]:
        """Fleet execution of all benchmark entries.

        1. **Prepare** (control node): reuse/recompute decisions, protein.yaml
           writes, MSA staging — file checks and small writes on shared Lustre.
        2. **Dispatch** (``fleet.run_all``): one ``stage`` item per stage that
           must run, across the workers, in dependency order
           (boltz -> contact -> haddock3). The whole step runs on the worker
           (writer = snapshot machine).
        3. **Finalize** (control node): read the io.json payloads back, write
           the completion markers, score, and build the per-entry result
           dicts (same shape as the serial path).
        """
        fleet_dir = work_root / "fleet"
        items: list[fleet.Item] = []
        plans: dict[str, dict] = {}
        for rec, bm in bm5_entries:
            entry_id = rec.record_id
            try:
                plans[entry_id] = self._prepare_bm5_entry(
                    ctx, bm, entry_id, settings, work_root, logs_root, items)
            except Exception as exc:
                ctx.log.error("benchmark_chain BM5 entry %s prepare failed: %s",
                              entry_id, exc)
                plans[entry_id] = {"track": bm.get("track", "bm5"),
                                   "error": str(exc)}
        for rec, bm in effector_entries:
            entry_id = rec.record_id
            try:
                plans[entry_id] = self._prepare_effector_entry(
                    ctx, bm, entry_id, settings, work_root, logs_root,
                    ppi_scores, items)
            except Exception as exc:
                ctx.log.error("benchmark_chain effector entry %s prepare failed: %s",
                              entry_id, exc)
                plans[entry_id] = {"track": "effector", "error": str(exc)}
        # An item that is already "done" in state but whose artifacts are
        # missing (prepare wanted to run it) is stale: requeue it.
        state = fleet.ItemState(fleet_dir)
        for it in items:
            entry = state.get(it.item_id)
            if entry is not None and entry["status"] == "done":
                state.requeue(it.item_id)
        if items:
            ctx.log.info(
                "benchmark_chain: dispatching %d stage items across %d workers",
                len(items), len(fcfg.workers))
            results = fleet.run_all(items, fcfg, fleet_dir, ctx.config)
        else:
            results = {}
        out: list[tuple[ProteinRecord, dict]] = []
        for rec, bm in bm5_entries:
            entry_id = rec.record_id
            try:
                result = self._finalize_bm5_entry(
                    ctx, bm, entry_id, settings, work_root, logs_root,
                    plans[entry_id], results)
            except Exception as exc:
                ctx.log.error("benchmark_chain BM5 entry %s failed: %s", entry_id, exc)
                result = {"entry": entry_id,
                          "track": bm.get("track", "bm5"), "status": "error",
                          "error": str(exc), "stages": {}, "docking": {}}
            out.append((rec, result))
        for rec, bm in effector_entries:
            entry_id = rec.record_id
            try:
                result = self._finalize_effector_entry(
                    ctx, bm, entry_id, settings, work_root, logs_root,
                    ppi_scores, plans[entry_id], results)
            except Exception as exc:
                ctx.log.error("benchmark_chain effector entry %s failed: %s",
                              entry_id, exc)
                result = {"entry": entry_id, "track": "effector",
                          "organism": bm.get("organism"),
                          "a": bm["a"]["name"], "b": bm["b"]["name"],
                          "ppi_score": ppi_scores.get(
                              f"{bm['a']['uniprot']}__{bm['b']['uniprot']}"),
                          "status": "error", "error": str(exc),
                          "stages": {}, "docking": {}}
            out.append((rec, result))
        return out

    def _prepare_bm5_entry(self, ctx: PluginContext, entry: dict, entry_id: str,
                           settings: dict, work_root: Path, logs_root: Path,
                           items: list) -> dict:
        """Control-node prepare for one BM5 entry; appends stage items to
        ``items`` and returns the per-entry plan used by finalize."""
        entry_dir = work_root / "entries" / entry_id
        logs = logs_root / entry_id
        logs.mkdir(parents=True, exist_ok=True)
        receptor = Path(entry["receptor"])
        ligand = Path(entry["ligand"])
        reference = Path(entry["reference"])
        ambig = Path(entry["ambig"])
        record_json = ctx.record.to_json()
        plan: dict = {"track": entry.get("track", "bm5"), "boltz": {},
                      "contact": None, "haddock3": {}}

        # Stage 1: BOLTZ2 monomers (scoring happens in finalize).
        for side in ("receptor", "ligand"):
            pdb_path = Path(entry[side])
            mon_dir = entry_dir / f"boltz_monomer_{side[0]}"
            label = f"boltz_monomer_{side[0]}[{entry_id}]"
            item_id = f"bm5_{entry_id}_boltz_{side[0]}"
            score_file = mon_dir / "score.json"
            try:
                seq = benchmark.extract_seq_from_pdb(pdb_path)
            except OSError:
                seq = ""
            if not seq:
                plan["boltz"][side] = {"mode": "error",
                                       "error": f"{side}: no standard-20 "
                                                f"sequence in {pdb_path.name}"}
                continue
            msa_cached = self._msa_for(ctx, seq, settings) is not None
            if score_file.exists():
                prev = json.loads(score_file.read_text())
                # A score computed with msa: empty is stale once a cached
                # MSA is available (1.5): recompute.
                if prev.get("msa") not in (None, "empty") or not msa_cached:
                    ctx.log.info("benchmark_chain [%s]: reusing monomer score %s",
                                 entry_id, side)
                    plan["boltz"][side] = {"mode": "reuse_score", "seq": seq,
                                           "score": prev}
                    continue
                ctx.log.info(
                    "benchmark_chain [%s]: re-scoring %s "
                    "(cached MSA now available)", entry_id, side)
            prep = self._boltz_prepare(ctx, seq, mon_dir, settings, label)
            if prep["mode"] == "reuse":
                plan["boltz"][side] = {"mode": "reuse", "seq": seq,
                                       "model": prep["model"],
                                       "msa_source": prep["msa_source"]}
            else:
                items.append(self._boltz_item(
                    item_id, mon_dir, record_json, settings,
                    ctx.config.user_plugin_settings("boltz2"), ctx.overrides))
                plan["boltz"][side] = {"mode": "run", "seq": seq,
                                       "item_id": item_id,
                                       "msa_source": prep["msa_source"]}

        # Stage 2: contact (PPLM-Contact on the experimental unbound
        # monomers; the MSA keys mirror the serial _contact, which derives
        # them from the PDB sequences).
        contact_dir = entry_dir / "contact"
        contact_txt = contact_dir / f"{contact_dir.name}.pred_contact.txt"
        contact_item_id: str | None = None
        if contact_txt.exists() and reuse.is_complete(contact_dir):
            ctx.log.info("benchmark_chain [%s]: reusing contact %s",
                         entry_id, contact_txt.name)
            plan["contact"] = {"mode": "reuse", "contact_txt": contact_txt,
                               "msa_keys": {}}
        else:
            contact_item_id = f"bm5_{entry_id}_contact"
            prep = self._contact_prepare(
                ctx, msa_cache.pdb_sequence(receptor),
                msa_cache.pdb_sequence(ligand), contact_dir, settings)
            payload = self._contact_payload(
                contact_dir, record_json, settings,
                ctx.config.user_plugin_settings("pplm"), ctx.overrides,
                mon_a=receptor, mon_b=ligand)
            items.append(fleet.Item(
                contact_item_id, "stage",
                cores=int(settings["contact_n_cpu"]),
                gpus=0 if str(settings.get("contact_gpu_id", "cpu")).strip().lower()
                    == "cpu" else 1,
                payload=payload))
            plan["contact"] = {"mode": "run", "item_id": contact_item_id,
                               "msa_keys": prep["msa_keys"]}

        # Stage 3: docking conditions (best-of-N seeds, 4.1). "restrained"
        # depends on the contact item only when one was created (a reused
        # contact has no item).
        conditions = [c.strip() for c in str(settings["bm5_conditions"]).split(",")
                      if c.strip()]
        seeds = self._haddock3_seeds(settings)
        for cond in conditions:
            if cond == "blind":
                restraints, restraints_tbl = None, None
            elif cond == "restrained":
                restraints, restraints_tbl = contact_txt, None
            elif cond == "oracle":
                restraints, restraints_tbl = None, ambig
            else:
                raise ValueError(f"unknown BM5 condition {cond!r}")
            dirs = self._cond_dirs(work_root, entry_id, cond, seeds)
            if all(self._read_capri(d) and reuse.is_complete(d) for d in dirs):
                rows: list[dict] = []
                for d in dirs:
                    rows.extend(self._read_capri(d))
                ctx.log.info("benchmark_chain [%s]: reusing %s caprieval scores",
                             entry_id, cond)
                plan["haddock3"][cond] = {"mode": "reuse",
                                          "summary": self._summarize_capri(rows)}
                continue
            item_ids: dict[int, str] = {}
            for seed, cond_dir in zip(seeds, dirs):
                if self._read_capri(cond_dir) and reuse.is_complete(cond_dir):
                    continue  # this seed already has complete scores
                item_id = f"bm5_{self._cond_item_id(entry_id, cond, seed, len(seeds))}"
                payload = self._haddock3_payload(
                    cond_dir, record_json, settings,
                    ctx.config.user_plugin_settings("haddock3"), ctx.overrides,
                    receptor=receptor, ligand=ligand,
                    restraints=restraints, reference=reference,
                    restraints_tbl=restraints_tbl)
                items.append(fleet.Item(
                    item_id, "stage", cores=int(settings["ncores"]), gpus=0,
                    depends_on=[contact_item_id]
                    if (cond == "restrained" and contact_item_id) else [],
                    payload=payload))
                item_ids[seed] = item_id
            plan["haddock3"][cond] = {"mode": "run", "item_ids": item_ids,
                                      "seeds": seeds}
        return plan

    def _prepare_effector_entry(self, ctx: PluginContext, entry: dict,
                                entry_id: str, settings: dict,
                                work_root: Path, logs_root: Path,
                                ppi_scores: dict, items: list) -> dict:
        """Control-node prepare for one effector entry; appends stage items
        to ``items`` and returns the per-entry plan used by finalize."""
        entry_dir = work_root / "entries" / entry_id
        logs = logs_root / entry_id
        logs.mkdir(parents=True, exist_ok=True)
        a, b = entry["a"], entry["b"]
        record_json = ctx.record.to_json()
        plan: dict = {"track": "effector", "boltz": {}, "contact": None,
                      "haddock3": {}}

        # Optional PPI gate (OFF by default).
        threshold = settings.get("ppi_threshold")
        score = ppi_scores.get(f"{a['uniprot']}__{b['uniprot']}")
        if threshold is not None and (score is None or score <= float(threshold)):
            ctx.log.info(
                "benchmark_chain [%s]: PPI score %s <= %s; skipping",
                entry_id, f"{score:.4f}" if score is not None else "n/a",
                threshold)
            plan["skipped"] = True
            return plan

        # Stage 1: BOLTZ2 monomers (cached-MSA aware, 1.5). If a monomer is
        # recomputed (a cached MSA became available), the contact/docking
        # dirs derived from it are stale and are removed (they re-run below).
        conditions = [c.strip() for c in str(settings["effector_conditions"]).split(",")
                      if c.strip()]
        invalidate = (entry_dir / "contact",) + tuple(
            work_root / "haddock3" / f"{entry_id}_{c}" for c in conditions)
        boltz_item_ids: list[str] = []
        for side, prot in (("a", a), ("b", b)):
            mon_dir = entry_dir / f"boltz_monomer_{side}"
            label = f"boltz_monomer_{side}[{entry_id}]"
            item_id = f"eff_{entry_id}_boltz_{side}"
            prep = self._boltz_prepare(ctx, prot["sequence"], mon_dir, settings,
                                       label, invalidate=invalidate)
            if prep["mode"] == "reuse":
                plan["boltz"][side] = {"mode": "reuse",
                                       "model": prep["model"],
                                       "msa_source": prep["msa_source"]}
            else:
                items.append(self._boltz_item(
                    item_id, mon_dir, record_json, settings,
                    ctx.config.user_plugin_settings("boltz2"), ctx.overrides))
                boltz_item_ids.append(item_id)
                plan["boltz"][side] = {"mode": "run", "item_id": item_id,
                                       "msa_source": prep["msa_source"]}

        # Stage 2: contact (on the predicted monomers). The monomer model
        # PDBs do not exist at prepare time (the boltz items may not have
        # run yet), so the contact item resolves them on the worker via
        # input_globs. The MSA keys use the entry sequences directly: a
        # BOLTZ2 model PDB contains exactly the input sequence, so this
        # matches the serial _contact's PDB-derived keys.
        contact_dir = entry_dir / "contact"
        contact_txt = contact_dir / f"{contact_dir.name}.pred_contact.txt"
        contact_item_id: str | None = None
        if contact_txt.exists() and reuse.is_complete(contact_dir):
            ctx.log.info("benchmark_chain [%s]: reusing contact %s",
                         entry_id, contact_txt.name)
            plan["contact"] = {"mode": "reuse", "contact_txt": contact_txt,
                               "msa_keys": {}}
        else:
            contact_item_id = f"eff_{entry_id}_contact"
            prep = self._contact_prepare(
                ctx, a["sequence"], b["sequence"], contact_dir, settings)
            payload = self._contact_payload(
                contact_dir, record_json, settings,
                ctx.config.user_plugin_settings("pplm"), ctx.overrides,
                mon_a_dir=entry_dir / "boltz_monomer_a",
                mon_b_dir=entry_dir / "boltz_monomer_b")
            items.append(fleet.Item(
                contact_item_id, "stage",
                cores=int(settings["contact_n_cpu"]),
                gpus=0 if str(settings.get("contact_gpu_id", "cpu")).strip().lower()
                    == "cpu" else 1,
                depends_on=boltz_item_ids,
                payload=payload))
            plan["contact"] = {"mode": "run", "item_id": contact_item_id,
                               "msa_keys": prep["msa_keys"]}

        # Stage 3: docking (no reference -> no caprieval; top models),
        # best-of-N seeds (4.1).
        seeds = self._haddock3_seeds(settings)
        for cond in conditions:
            if cond == "restrained":
                restraints = contact_txt
            elif cond == "blind":
                restraints = None
            else:
                raise ValueError(f"unknown effector condition {cond!r}")
            dirs = self._cond_dirs(work_root, entry_id, cond, seeds)
            if all(self._top_models(self._haddock3_run_dir(d), n=1)
                   and reuse.is_complete(d) for d in dirs):
                ctx.log.info("benchmark_chain [%s]: reusing %s models",
                             entry_id, cond)
                plan["haddock3"][cond] = {"mode": "reuse", "seeds": seeds}
                continue
            item_ids: dict[int, str] = {}
            for seed, cond_dir in zip(seeds, dirs):
                if (self._top_models(self._haddock3_run_dir(cond_dir), n=1)
                        and reuse.is_complete(cond_dir)):
                    continue  # this seed already has top models
                item_id = f"eff_{self._cond_item_id(entry_id, cond, seed, len(seeds))}"
                payload = self._haddock3_payload(
                    cond_dir, record_json, settings,
                    ctx.config.user_plugin_settings("haddock3"), ctx.overrides,
                    receptor_dir=entry_dir / "boltz_monomer_a",
                    ligand_dir=entry_dir / "boltz_monomer_b",
                    restraints=restraints, reference=None)
                items.append(fleet.Item(
                    item_id, "stage", cores=int(settings["ncores"]), gpus=0,
                    depends_on=[contact_item_id] if contact_item_id else [],
                    payload=payload))
                item_ids[seed] = item_id
            plan["haddock3"][cond] = {"mode": "run", "item_ids": item_ids,
                                      "seeds": seeds}
        return plan

    def _finalize_bm5_entry(self, ctx: PluginContext, entry: dict, entry_id: str,
                            settings: dict, work_root: Path, logs_root: Path,
                            plan: dict, results: dict) -> dict:
        """Control-node finalize for one BM5 entry (fleet path)."""
        entry_dir = work_root / "entries" / entry_id
        logs = logs_root / entry_id
        logs.mkdir(parents=True, exist_ok=True)
        contacts5 = Path(entry["contacts5"])

        result: dict = {
            "entry": entry_id, "track": entry.get("track", "bm5"),
            "pdb": entry["pdb"],
            "i_rmsd": entry.get("i_rmsd"), "status": "ok", "error": None,
            "stages": {}, "docking": {}, "contact_score": None,
            "monomer_prediction": None, "durations": {},
        }
        if plan.get("error"):
            result["status"] = "error"
            result["error"] = plan["error"]
            return result

        # Stage 1: BOLTZ2 monomer prediction + scoring vs ground truth.
        out: dict = {}
        for side in ("receptor", "ligand"):
            pdb_path = Path(entry[side])
            mon_dir = entry_dir / f"boltz_monomer_{side[0]}"
            score_file = mon_dir / "score.json"
            p = plan["boltz"].get(side, {})
            result["durations"][f"boltz_{side[0]}"] = self._stage_duration(mon_dir)
            try:
                if p.get("mode") == "error":
                    raise RuntimeError(p["error"])
                if p.get("mode") == "reuse_score":
                    out[side] = p["score"]
                    continue
                if p.get("mode") == "reuse":
                    model = p["model"]
                else:
                    io = results.get(p["item_id"], {})
                    if io.get("status") != "ok":
                        raise RuntimeError(
                            f"boltz {side} failed: "
                            f"{io.get('error') or 'not scheduled'}")
                    model, _ = self._boltz_finalize(
                        ctx, mon_dir, p["msa_source"],
                        f"boltz_monomer_{side[0]}[{entry_id}]",
                        logs / f"boltz_{side[0]}.log", io)
                metrics = benchmark.score_structure(model, pdb_path)
                metrics["model"] = str(model)
                metrics["reference"] = str(pdb_path)
                metrics["sequence_length"] = len(p["seq"])
                metrics["msa"] = p.get("msa_source")
                tmp = score_file.with_name(score_file.name + ".tmp")
                tmp.write_text(json.dumps(metrics, indent=2))
                os.replace(tmp, score_file)
                out[side] = metrics
            except Exception as exc:
                out[side] = {"error": str(exc)}
        result["monomer_prediction"] = out

        # Stage 2: contact.
        contact_dir = entry_dir / "contact"
        cp = plan["contact"]
        if cp["mode"] == "reuse":
            contact_txt = cp["contact_txt"]
        else:
            io = results.get(cp["item_id"], {})
            if io.get("status") != "ok":
                raise RuntimeError(
                    f"pplm_contact failed: {io.get('error') or 'not scheduled'}")
            contact_txt = self._contact_finalize(
                ctx, contact_dir, cp["msa_keys"], "pplm_contact",
                logs / "contact.log", io)
        result["stages"]["contact"] = str(contact_txt)
        result["durations"]["contact"] = self._stage_duration(contact_dir)

        # Stage 3: docking (blind / restrained / oracle), scored by caprieval
        # (best-of-N merge across seeds, 4.1).
        conditions = [c.strip() for c in str(settings["bm5_conditions"]).split(",")
                      if c.strip()]
        seeds = self._haddock3_seeds(settings)
        result["haddock3_seeds"] = seeds
        for cond in conditions:
            hp = plan["haddock3"][cond]
            if hp["mode"] == "reuse":
                result["docking"][cond] = hp["summary"]
                continue
            cond_seeds = hp.get("seeds", seeds)
            dirs = self._cond_dirs(work_root, entry_id, cond, cond_seeds)
            item_ids = hp.get("item_ids") or {}
            rows_all: list[dict] = []
            errors: list[str] = []
            for seed, cond_dir in zip(cond_seeds, dirs):
                if seed in item_ids:
                    io = results.get(item_ids[seed], {})
                    if io.get("status") != "ok":
                        errors.append(
                            f"seed {seed}: {io.get('error') or 'not scheduled'}")
                        result["durations"][f"haddock3_{cond}_s{seed}"] = \
                            self._stage_duration(cond_dir)
                        continue
                    self._copy_haddock3_log(cond_dir, logs / f"haddock3_{cond}.log")
                    capri_files = [Path(p) for p in io.get("outputs", {}).values()
                                   if p.endswith("capri_ss.tsv")]
                    if not capri_files:
                        capri_files = sorted(
                            (cond_dir / "output" / "haddock3_run").glob("*/capri_ss.tsv"))
                    capri = self._read_capri(cond_dir, capri_files=capri_files)
                    if not capri:
                        errors.append(f"seed {seed}: no capri_ss.tsv under {cond_dir}")
                        result["durations"][f"haddock3_{cond}_s{seed}"] = \
                            self._stage_duration(cond_dir)
                        continue
                    reuse.write_done(cond_dir, capri_files)
                    rows_all.extend(capri)
                else:
                    rows_all.extend(self._read_capri(cond_dir))
                result["durations"][f"haddock3_{cond}_s{seed}"] = \
                    self._stage_duration(cond_dir)
            if rows_all:
                summary = self._summarize_capri(rows_all)
                if errors:
                    summary["seeds_failed"] = len(errors)
                result["docking"][cond] = summary
            else:
                result["docking"][cond] = {"error": "; ".join(errors)}

        # Stage 4: contact scoring (predicted vs experimental interface).
        result["contact_score"] = self._score_contacts(contact_txt, contacts5)
        return result

    def _finalize_effector_entry(self, ctx: PluginContext, entry: dict,
                                 entry_id: str, settings: dict,
                                 work_root: Path, logs_root: Path,
                                 ppi_scores: dict, plan: dict,
                                 results: dict) -> dict:
        """Control-node finalize for one effector entry (fleet path)."""
        entry_dir = work_root / "entries" / entry_id
        logs = logs_root / entry_id
        logs.mkdir(parents=True, exist_ok=True)
        a, b = entry["a"], entry["b"]
        pair_key = f"{a['uniprot']}__{b['uniprot']}"

        result: dict = {
            "entry": entry_id, "track": "effector",
            "organism": entry.get("organism"),
            "a": a["name"], "b": b["name"],
            "ppi_score": ppi_scores.get(pair_key),
            "status": "ok", "error": None,
            "stages": {}, "docking": {}, "durations": {},
        }
        if plan.get("error"):
            result["status"] = "error"
            result["error"] = plan["error"]
            return result
        if plan.get("skipped"):
            result["status"] = "skipped"
            result["skip_reason"] = "ppi_below_threshold"
            return result

        # Stage 1: BOLTZ2 monomers.
        mon_a = mon_b = None
        msa_a = msa_b = None
        for side, _prot in (("a", a), ("b", b)):
            mon_dir = entry_dir / f"boltz_monomer_{side}"
            p = plan["boltz"][side]
            if p["mode"] == "reuse":
                model = p["model"]
            else:
                io = results.get(p["item_id"], {})
                if io.get("status") != "ok":
                    raise RuntimeError(
                        f"boltz {side} failed: {io.get('error') or 'not scheduled'}")
                model, _ = self._boltz_finalize(
                    ctx, mon_dir, p["msa_source"],
                    f"boltz_monomer_{side}[{entry_id}]",
                    logs / f"boltz_{side}.log", io)
            if side == "a":
                mon_a, msa_a = model, p["msa_source"]
            else:
                mon_b, msa_b = model, p["msa_source"]
        result["stages"]["monomer_a"] = str(mon_a)
        result["stages"]["monomer_b"] = str(mon_b)
        result["msa_source"] = {"a": msa_a, "b": msa_b}
        result["durations"]["boltz_a"] = self._stage_duration(
            entry_dir / "boltz_monomer_a")
        result["durations"]["boltz_b"] = self._stage_duration(
            entry_dir / "boltz_monomer_b")

        # Stage 2: contact.
        contact_dir = entry_dir / "contact"
        cp = plan["contact"]
        if cp["mode"] == "reuse":
            contact_txt = cp["contact_txt"]
        else:
            io = results.get(cp["item_id"], {})
            if io.get("status") != "ok":
                raise RuntimeError(
                    f"pplm_contact failed: {io.get('error') or 'not scheduled'}")
            contact_txt = self._contact_finalize(
                ctx, contact_dir, cp["msa_keys"], "pplm_contact",
                logs / "contact.log", io)
        result["stages"]["contact"] = str(contact_txt)
        result["durations"]["contact"] = self._stage_duration(contact_dir)

        # Stage 3: docking (no reference -> no caprieval; top models),
        # best-of-N merge across seeds (4.1).
        conditions = [c.strip() for c in str(settings["effector_conditions"]).split(",")
                      if c.strip()]
        seeds = self._haddock3_seeds(settings)
        result["haddock3_seeds"] = seeds
        for cond in conditions:
            hp = plan["haddock3"][cond]
            cond_seeds = hp.get("seeds", seeds)
            dirs = self._cond_dirs(work_root, entry_id, cond, cond_seeds)
            models_all: list[Path] = []
            errors: list[str] = []
            if hp["mode"] == "reuse":
                for seed, d in zip(cond_seeds, dirs):
                    models_all.extend(self._top_models(self._haddock3_run_dir(d), n=3))
                    result["durations"][f"haddock3_{cond}_s{seed}"] = \
                        self._stage_duration(d)
            else:
                item_ids = hp.get("item_ids") or {}
                for seed, cond_dir in zip(cond_seeds, dirs):
                    if seed in item_ids:
                        io = results.get(item_ids[seed], {})
                        if io.get("status") != "ok":
                            errors.append(
                                f"seed {seed}: {io.get('error') or 'not scheduled'}")
                            result["durations"][f"haddock3_{cond}_s{seed}"] = \
                                self._stage_duration(cond_dir)
                            continue
                        self._copy_haddock3_log(cond_dir, logs / f"haddock3_{cond}.log")
                        model_files = [Path(p) for p in io.get("outputs", {}).values()
                                       if re.search(r"cluster_\d+_model_\d+\.pdb$", p)]
                        if not model_files:
                            model_files = sorted(
                                self._haddock3_run_dir(cond_dir).glob(
                                    "*/cluster_*_model_*.pdb"))
                        models = self._top_models(self._haddock3_run_dir(cond_dir),
                                                  n=3, model_files=model_files)
                        if not models:
                            errors.append(f"seed {seed}: no top models under {cond_dir}")
                            result["durations"][f"haddock3_{cond}_s{seed}"] = \
                                self._stage_duration(cond_dir)
                            continue
                        reuse.write_done(cond_dir, models)
                        models_all.extend(models)
                    else:
                        models_all.extend(
                            self._top_models(self._haddock3_run_dir(cond_dir), n=3))
                    result["durations"][f"haddock3_{cond}_s{seed}"] = \
                        self._stage_duration(cond_dir)
            merged: list[Path] = []
            for m in models_all:
                if m not in merged:
                    merged.append(m)
            if merged:
                result["docking"][cond] = [str(m) for m in merged[:3]]
            else:
                result["docking"][cond] = {"error": "; ".join(errors)}
        return result

    # ------------------------------------------------------------------
    # fleet item payload builders
    # ------------------------------------------------------------------

    @staticmethod
    def _boltz_item(item_id: str, mon_dir: Path, record_json: str,
                    settings: dict, user_settings: dict,
                    overrides: dict) -> fleet.Item:
        """One BOLTZ2 monomer as a fleet stage item (GPU stage)."""
        return fleet.Item(
            item_id=item_id, kind="stage", cores=1, gpus=1,
            payload={
                "workdir": str(mon_dir),
                "plugin": "boltz2",
                "record_json": record_json,
                "inputs": {},
                "settings": {"devices": settings["boltz_devices"],
                             "recycling_steps": settings["recycling_steps"]},
                "user_settings": user_settings,
                "overrides": overrides,
                "extra_env": {},
                "config_path": str(PLUGINS_ROOT / "boltz2" / "adapter_orchestrator.yaml"),
                # Resolved on the worker (its own GPUs): an explicit index
                # pins it, "auto" picks the worker's freest GPU.
                "gpu_setting": settings["boltz_gpu"],
            },
        )

    @staticmethod
    def _contact_payload(contact_dir: Path, record_json: str, settings: dict,
                         user_settings: dict, overrides: dict,
                         mon_a: Path | None = None, mon_b: Path | None = None,
                         mon_a_dir: Path | None = None,
                         mon_b_dir: Path | None = None) -> dict:
        """The stage-item payload for one PPLM-Contact run.

        ``mon_a``/``mon_b`` (known PDB paths) are passed as plain inputs;
        ``mon_a_dir``/``mon_b_dir`` (BOLTZ2 workdirs whose model PDB is only
        known once the boltz item finished) are resolved on the worker via
        ``input_globs``.
        """
        payload: dict = {
            "workdir": str(contact_dir),
            "plugin": "pplm",
            "record_json": record_json,
            "inputs": {"script": str(PPLM_ROOT / "run_pplm-contact.py")},
            "settings": {"n_cpu": settings["contact_n_cpu"], "gpu_id": "0"},
            "user_settings": user_settings,
            "overrides": overrides,
            "extra_env": {},  # PIFBIF_UNIREF30 injected per worker by run_item
            "config_path": None,
            "gpu_setting": settings["contact_gpu_id"],
        }
        if mon_a is not None and mon_b is not None:
            payload["inputs"]["monA"] = str(mon_a)
            payload["inputs"]["monB"] = str(mon_b)
        else:
            glob = "*/predictions/*/*_model_0.pdb"
            payload["input_globs"] = {
                "monA": {"dir": str(mon_a_dir), "glob": glob},
                "monB": {"dir": str(mon_b_dir), "glob": glob},
            }
        return payload

    @staticmethod
    def _haddock3_payload(cond_dir: Path, record_json: str, settings: dict,
                          user_settings: dict, overrides: dict,
                          receptor: Path | None = None, ligand: Path | None = None,
                          receptor_dir: Path | None = None,
                          ligand_dir: Path | None = None,
                          restraints: Path | None = None,
                          reference: Path | None = None,
                          restraints_tbl: Path | None = None) -> dict:
        """The stage-item payload for one HADDOCK3 docking condition.

        ``receptor``/``ligand`` (known PDB paths, e.g. BM5 experimental
        structures) are plain inputs; ``receptor_dir``/``ligand_dir``
        (BOLTZ2 workdirs, effector track) are resolved on the worker via
        ``input_globs``.
        """
        inputs: dict = {
            "restraints": str(restraints) if restraints else "",
            "reference": str(reference) if reference else "",
            "restraints_tbl": str(restraints_tbl) if restraints_tbl else "",
        }
        payload: dict = {
            "workdir": str(cond_dir),
            "plugin": "haddock3",
            "record_json": record_json,
            "inputs": inputs,
            "settings": {k: settings[k] for k in _H3_KEYS if k in settings},
            "user_settings": user_settings,
            "overrides": overrides,
            "extra_env": {},
            "config_path": None,
        }
        if receptor is not None and ligand is not None:
            inputs["receptor"] = str(receptor)
            inputs["ligand"] = str(ligand)
        else:
            glob = "*/predictions/*/*_model_0.pdb"
            payload["input_globs"] = {
                "receptor": {"dir": str(receptor_dir), "glob": glob},
                "ligand": {"dir": str(ligand_dir), "glob": glob},
            }
        return payload

    # ------------------------------------------------------------------
    # PPI scan (effector track, batch-level)
    # ------------------------------------------------------------------

    def _ppi_scan_effectors(self, ctx: PluginContext, effector_entries: list,
                            work_root: Path, logs_root: Path,
                            settings: dict) -> dict:
        """Run a PPLM PPI scan over all effector pairs; return {pair_key: score}."""
        seqs: dict[str, str] = {}
        for entry in effector_entries:
            for side in ("a", "b"):
                p = entry[side]
                seqs.setdefault(p["uniprot"], p["sequence"])
        pairs = [
            {"a": entry["a"]["uniprot"], "b": entry["b"]["uniprot"],
             "seq_a": seqs[entry["a"]["uniprot"]],
             "seq_b": seqs[entry["b"]["uniprot"]]}
            for entry in effector_entries
        ]
        ppi_dir = work_root / "ppi"
        ppi_dir.mkdir(parents=True, exist_ok=True)
        pairs_path = ppi_dir / "pairs.json"
        pairs_bytes = json.dumps(pairs).encode()
        pairs_path.write_bytes(pairs_bytes)
        pairs_hash = hashlib.sha256(pairs_bytes).hexdigest()
        scores_path = ppi_dir / "ppi_scores.json"
        hash_path = ppi_dir / "pairs.sha256"
        if scores_path.exists() and hash_path.exists():
            if hash_path.read_text().strip() == pairs_hash:
                existing = json.loads(scores_path.read_text())
                ctx.log.info(
                    "benchmark_chain [ppi_scan_effectors]: reusing %d PPI scores "
                    "(pairs hash matches)", len(existing))
                return {f"{s['a']}__{s['b']}": s["score"] for s in existing}
            ctx.log.warning(
                "benchmark_chain [ppi_scan_effectors]: pair set changed "
                "(hash mismatch); re-running PPI scan")
        cmd = [
            "conda", "run", "--no-capture-output", "-n", self._env(ctx, "pplm", "PPLM"),
            "python", str(PLUGINS_ROOT / "pplm" / "ppi_batch.py"), "score",
            str(pairs_path), str(ppi_dir),
            "--n_gpus", str(settings.get("n_gpus", 2)),
            "--gpu_ids", str(settings.get("gpu_ids", "0,1")),
        ]
        self._run_cmd(ctx, cmd, "ppi_scan_effectors",
                      log_path=logs_root / "ppi_scan.log",
                      timeout=float(settings.get("ppi_scan_timeout", 0)) or None)
        scores = json.loads((ppi_dir / "ppi_scores.json").read_text())
        # Written only after a successful scan: doubles as the completion
        # marker (a partial ppi_scores.json without it is re-run on resume).
        hash_path.write_text(pairs_hash)
        return {f"{s['a']}__{s['b']}": s["score"] for s in scores}

    # ------------------------------------------------------------------
    # main
    # ------------------------------------------------------------------

    def run(self, record: ProteinRecord, ctx: PluginContext) -> PluginResult:
        start = time.monotonic()
        records = ctx.records or [record]
        settings = {**self.DEFAULTS, **ctx.settings}
        batch_id = str(ctx.settings.get("batch_id") or record.record_id)
        work_root = ctx.cache_dir / "work" / f"batch_{batch_id}" / "benchmark"
        export_root = ctx.exports_dir / batch_id / "benchmark"
        logs_root = work_root / "logs"
        work_root.mkdir(parents=True, exist_ok=True)
        logs_root.mkdir(parents=True, exist_ok=True)

        bm5_entries: list[tuple[ProteinRecord, dict]] = []
        effector_entries: list[tuple[ProteinRecord, dict]] = []
        n_validation = 0
        for rec in records:
            bm = rec.flags.get("benchmark")
            if not bm:
                continue
            if bm.get("track") == "bm5":
                bm5_entries.append((rec, bm))
            elif bm.get("track") == "effector_validation":
                # Known effector-host complexes (4.2): run through the BM5
                # code path (receptor/ligand PDBs + reference + ambig +
                # contacts5), like bm5 entries.
                bm5_entries.append((rec, bm))
                n_validation += 1
            elif bm.get("track") == "effector":
                effector_entries.append((rec, bm))
            else:
                ctx.log.warning("benchmark_chain: unknown track %r for %s",
                                bm.get("track"), rec.record_id)

        manifest: dict = {
            "batch_id": batch_id,
            "pipeline": "pipeline_benchmark",
            "created_at": datetime.now(UTC).isoformat(),
            "n_bm5": len(bm5_entries) - n_validation,
            "n_validation": n_validation,
            "n_effector_pairs": len(effector_entries),
            "settings": {k: settings[k] for k in (
                "ncores", "sampling", "nemsteps", "contact_prob_cutoff",
                "max_restraints", "bm5_conditions", "effector_conditions",
                "ppi_threshold", "n_gpus", "gpu_ids", "boltz_gpu")},
            "entries": [],
        }

        # Resume: seed the entries from the previous run's export so a
        # resumed run never loses previously recorded entries (the loop
        # reprocesses every entry and updates its record in place).
        export_root.mkdir(parents=True, exist_ok=True)
        manifest_path = export_root / "manifest.json"
        if manifest_path.exists():
            try:
                prev = json.loads(manifest_path.read_text())
            except (json.JSONDecodeError, OSError):
                prev = None
            if (isinstance(prev, dict)
                    and prev.get("batch_id") == batch_id
                    and prev.get("pipeline") == "pipeline_benchmark"
                    and isinstance(prev.get("entries"), list)):
                manifest["entries"] = prev["entries"]
                ctx.log.info(
                    "benchmark_chain: resuming with %d previously recorded "
                    "entries", len(manifest["entries"]))
        # manifest.jsonl is a per-run incremental log (rebuilt as entries
        # are reprocessed on resume).
        (export_root / "manifest.jsonl").unlink(missing_ok=True)

        # Incremental-export throttle: a full manifest/summary rebuild is
        # O(n), so rebuilding per entry is O(n²) I/O at 7k entries. Rebuild
        # every export_every entries or every export_every_minutes; every
        # entry is additionally appended to manifest.jsonl immediately.
        export_every = int(settings.get("export_every", 25))
        export_every_s = float(settings.get("export_every_minutes", 10)) * 60
        last_export = time.monotonic()
        n_since_export = 0

        # PPI scan for the effector track (one batch-level GPU job).
        ppi_scores: dict = {}
        if effector_entries:
            ppi_scores = self._ppi_scan_effectors(
                ctx, [bm for _rec, bm in effector_entries],
                work_root, logs_root, settings)

        # Fleet (3.7): when use_fleet is on and workers are configured, the
        # per-pair stages run as fleet items (_run_entries_fleet) and the
        # MSA precompute pass below goes through the fleet as well.
        fcfg = self._fleet_config(ctx, settings)

        # MSA precompute pass (1.5): fill the per-protein MSA cache before
        # any BOLTZ2 / contact run, so the whole run is MSA-consistent
        # (every BOLTZ2 model is built from a real MSA and the contact
        # stage skips HHblits). Needs a staged UniRef30 to be fast.
        if (msa_cache.enabled(settings)
                and str(settings.get("msa_precompute", "true")).strip().lower()
                not in ("0", "false", "no", "off")):
            seqs: dict[str, str] = {}
            for rec, bm in bm5_entries:
                for side in ("receptor", "ligand"):
                    s = benchmark.extract_seq_from_pdb(Path(bm[side]))
                    if s:
                        seqs[f"{rec.record_id}:{side}"] = s
            for rec, bm in effector_entries:
                for side in ("a", "b"):
                    s = bm[side].get("sequence")
                    if s:
                        seqs[f"{rec.record_id}:{side}"] = s
            if seqs:
                db_prefixes = msa_precompute.msa_db_prefixes(settings)
                n_cpu = int(settings.get("precompute_n_cpu", 8))
                if fcfg is not None:
                    fleet_dir = work_root / "fleet"
                    results = fleet.run_msa_items(
                        seqs, fcfg, fleet_dir, ctx.config, ctx.cache_dir,
                        db_prefixes, msa_precompute.default_hhblits(),
                        n_cpu=n_cpu,
                        timeout=float(settings.get("precompute_timeout", 3600.0)))
                    ctx.log.info("benchmark_chain: MSA precompute via fleet "
                                "(%d workers, %d DBs)",
                                len(fcfg.workers), len(db_prefixes))
                else:
                    results = msa_precompute.precompute(
                        ctx.cache_dir, seqs, db_prefixes,
                        msa_precompute.default_hhblits(),
                        n_cpu=n_cpu,
                        parallel=int(settings.get("precompute_parallel", 4)),
                        max_cores=int(settings.get("precompute_max_cores", 16)),
                        timeout=float(settings.get("precompute_timeout", 3600.0)))
                n_new = sum(1 for v in results.values() if v == "new")
                n_cached = sum(1 for v in results.values() if v == "cached")
                n_err = sum(1 for v in results.values()
                           if v.startswith("error"))
                ctx.log.info(
                    "benchmark_chain: MSA precompute: %d new, %d cached, "
                    "%d errors (%d unique sequences)",
                    n_new, n_cached, n_err, len(set(seqs.values())))

        def record_result(rec: ProteinRecord, result: dict) -> None:
            """Manifest upsert + provenance + throttled incremental export."""
            nonlocal n_since_export, last_export
            self._upsert_entry(manifest, result)
            rec.add_provenance(ProvenanceEntry(
                source="benchmark_chain", status=result["status"],
                error=result.get("error"), fetched_at=datetime.now(UTC)))
            # Incremental export: a multi-day/week run must survive an
            # interruption with its results so far on disk.
            self._append_entry(ctx, export_root, result)
            n_since_export += 1
            if (n_since_export >= export_every
                    or time.monotonic() - last_export >= export_every_s):
                self._write_exports(ctx, export_root, manifest)
                n_since_export = 0
                last_export = time.monotonic()

        if fcfg is not None:
            # Fleet path (3.7): prepare every entry, dispatch all stage
            # items across the workers (deps boltz -> contact -> haddock3),
            # then finalize the results on the control node.
            for rec, result in self._run_entries_fleet(
                    ctx, bm5_entries, effector_entries, ppi_scores,
                    settings, work_root, logs_root, fcfg):
                record_result(rec, result)
        else:
            for rec, bm in bm5_entries:
                entry_id = rec.record_id
                ctx.log.info("benchmark_chain BM5 entry %s", entry_id)
                try:
                    result = self._run_bm5_entry(ctx, bm, entry_id, settings,
                                                 work_root, logs_root)
                except Exception as exc:
                    ctx.log.error("benchmark_chain BM5 entry %s failed: %s",
                                  entry_id, exc)
                    result = {"entry": entry_id,
                              "track": bm.get("track", "bm5"),
                              "status": "error", "error": str(exc),
                              "stages": {}, "docking": {}}
                record_result(rec, result)

            for rec, bm in effector_entries:
                entry_id = rec.record_id
                ctx.log.info("benchmark_chain effector entry %s", entry_id)
                try:
                    result = self._run_effector_entry(ctx, bm, entry_id, settings,
                                                      work_root, logs_root,
                                                      ppi_scores)
                except Exception as exc:
                    ctx.log.error("benchmark_chain effector entry %s failed: %s",
                                  entry_id, exc)
                    # Keep the PPI score in the manifest even when the entry
                    # failed before docking (the PPI scan is the primary output
                    # for the full-database benchmark).
                    result = {"entry": entry_id, "track": "effector",
                              "organism": bm.get("organism"),
                              "a": bm["a"]["name"], "b": bm["b"]["name"],
                              "ppi_score": ppi_scores.get(
                                  f"{bm['a']['uniprot']}__{bm['b']['uniprot']}"),
                              "status": "error", "error": str(exc),
                              "stages": {}, "docking": {}}
                record_result(rec, result)

        self._write_exports(ctx, export_root, manifest)

        ok = sum(1 for e in manifest["entries"] if e["status"] == "ok")
        skipped = sum(1 for e in manifest["entries"] if e["status"] == "skipped")
        duration = time.monotonic() - start
        if not manifest["entries"]:
            return PluginResult(status="error",
                                error="no benchmark entries in batch",
                                duration=duration)
        if ok == 0 and skipped == 0:
            return PluginResult(
                status="error",
                error=f"all {len(manifest['entries'])} entries failed (see manifest)",
                duration=duration)
        return PluginResult(
            status="ok",
            data={"n_ok": ok,
                  "n_failed": len(manifest["entries"]) - ok - skipped,
                  "n_skipped": skipped,
                  "exports": str(export_root)},
            artifacts=[str(export_root)],
            duration=duration,
        )

    # ------------------------------------------------------------------
    # exports
    # ------------------------------------------------------------------

    @staticmethod
    def _upsert_entry(manifest: dict, result: dict) -> None:
        """Append ``result`` or replace the existing entry with the same id
        (resume reprocesses every entry and updates its record in place)."""
        for i, e in enumerate(manifest["entries"]):
            if e.get("entry") == result.get("entry"):
                manifest["entries"][i] = result
                return
        manifest["entries"].append(result)

    def _append_entry(self, ctx: PluginContext, export_root: Path,
                      entry: dict) -> None:
        """Append one entry to ``manifest.jsonl`` (per-run incremental log).

        A single small write() is effectively atomic on POSIX; a torn
        trailing line can only occur on a power loss mid-write, and
        consumers of the log should skip malformed trailing lines.
        """
        export_root.mkdir(parents=True, exist_ok=True)
        with (export_root / "manifest.jsonl").open("a") as fh:
            fh.write(json.dumps(entry) + "\n")

    def _write_exports(self, ctx: PluginContext, export_root: Path,
                       manifest: dict) -> None:
        """Full rebuild of manifest.json + summary.md (throttled call)."""
        export_root.mkdir(parents=True, exist_ok=True)
        (export_root / "manifest.json").write_text(json.dumps(manifest, indent=2))

        def fmt(x):
            return f"{x:.3f}" if isinstance(x, (int, float)) else "-"

        def dockq(d, cond):
            v = d.get(cond)
            return v.get("best_dockq") if isinstance(v, dict) else None

        def top10(d, cond):
            v = d.get(cond)
            return "yes" if isinstance(v, dict) and v.get("top10_success") else "-"

        def mon_metric(mp, side, key):
            v = mp.get(side)
            if isinstance(v, dict) and v.get(key) is not None:
                return fmt(v[key])
            return "-"

        def mon_msa(mp, side):
            v = mp.get(side)
            return v.get("msa") if isinstance(v, dict) and v.get("msa") else "-"

        lines = [
            f"# pipeline_benchmark — batch {manifest['batch_id']}",
            "",
            f"- BM5 complexes: {manifest['n_bm5']}",
            f"- Validation complexes: {manifest.get('n_validation', 0)}",
            f"- Effector pairs: {manifest['n_effector_pairs']}",
            f"- settings: {manifest['settings']}",
            "",
            "## BM5 docking (best DockQ per condition; top-10 success = DockQ>0.23)",
            "",
            "| entry | pdb | iRMSD | blind | restrained | oracle | top10 b/r/o |",
            "|---|---|---|---|---|---|---|",
        ]
        for e in manifest["entries"]:
            if e.get("track") not in ("bm5", "effector_validation"):
                continue
            d = e.get("docking", {})
            lines.append(
                f"| {e['entry']} | {e.get('pdb', '')} | {fmt(e.get('i_rmsd'))} "
                f"| {fmt(dockq(d, 'blind'))} | {fmt(dockq(d, 'restrained'))} "
                f"| {fmt(dockq(d, 'oracle'))} "
                f"| {top10(d, 'blind')}/{top10(d, 'restrained')}/{top10(d, 'oracle')} |"
            )
        lines += [
            "",
            "## BM5 monomer prediction (BOLTZ2 vs ground-truth unbound PDB)",
            "",
            "| entry | pdb | rec RMSD | rec TM | lig RMSD | lig TM | MSA rec/lig |",
            "|---|---|---|---|---|---|---|",
        ]
        for e in manifest["entries"]:
            if e.get("track") not in ("bm5", "effector_validation"):
                continue
            mp = e.get("monomer_prediction") or {}
            lines.append(
                f"| {e['entry']} | {e.get('pdb', '')} "
                f"| {mon_metric(mp, 'receptor', 'ca_rmsd')} "
                f"| {mon_metric(mp, 'receptor', 'tm_score')} "
                f"| {mon_metric(mp, 'ligand', 'ca_rmsd')} "
                f"| {mon_metric(mp, 'ligand', 'tm_score')} "
                f"| {mon_msa(mp, 'receptor')}/{mon_msa(mp, 'ligand')} |"
            )
        lines += [
            "",
            "## Effector pairs (PPI score + restrained docking)",
            "",
            "| entry | organism | a | b | PPI score | docking | MSA a/b |",
            "|---|---|---|---|---|---|---|",
        ]
        for e in manifest["entries"]:
            if e.get("track") != "effector":
                continue
            ppi = e.get("ppi_score")
            ppi_s = f"{ppi:.4f}" if isinstance(ppi, (int, float)) else "-"
            if e.get("status") == "skipped":
                dock_s = f"skipped ({e.get('skip_reason', 'ppi_below_threshold')})"
            else:
                dock = e.get("docking", {})
                dock_s = ", ".join(
                    f"{c}:{len(v)} models" for c, v in dock.items()
                    if isinstance(v, list)
                ) or "-"
            ms = e.get("msa_source") or {}
            msa_s = f"{ms.get('a') or '-'}/{ms.get('b') or '-'}"
            lines.append(
                f"| {e['entry']} | {e.get('organism', '')} | {e.get('a', '')} "
                f"| {e.get('b', '')} | {ppi_s} | {dock_s} | {msa_s} |"
            )
        lines += [
            "",
            "## MSA source",
            "",
            "`cache` = the monomer's HHblits search against UniRef30 was found in the",
            "shared MSA cache (`cache/msa/`) and fed to BOLTZ2; `empty` = the model was",
            "built without an MSA (older runs, or no cache entry — treat its quality",
            "metrics with caution).",
            "",
            "Validation-track caveat: the receptor/ligand PDBs are the BOUND chains",
            "extracted from the crystal structures (no unbound structures are available",
            "for these complexes), so monomer prediction and docking start from bound",
            "conformations rather than predicted unbound ones.",
            "",
        ]
        (export_root / "summary.md").write_text("\n".join(lines) + "\n")
        ctx.log.info("benchmark_chain exports written to %s", export_root)
