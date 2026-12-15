"""effector_scanner — effector-vs-genome PPI scan pipeline (in-process).

The single step of the batch pipeline ``Effector_scanner1``. Operates on the
whole record batch (``ctx.records``); each record's
``flags["effector_scanner"]`` describes one input protein:

* role ``effector`` — a protein from ``<input_dir>/effectors.fasta``
* role ``genome``   — a protein from ``<input_dir>/genome.fasta``

Flow:

  1. PPLM PPI scan: every effector x every genome protein (one batch GPU
     job via ``ppi_batch.py``)
  2. keep pairs with PPI score > ``ppi_threshold`` (default 0.95)
  3. per kept pair:
       - BOLTZ2 monomer prediction for each unique protein (individual
         sequences are written to BOLTZ2 ``protein.yaml`` inputs)
       - PPLM-Contact on the two monomer PDBs -> predicted interface contacts
       - HADDOCK3 restrained docking (contact restraints; no reference)
  4. outputs to ``<input_dir>/output/``: ``ppi_scores.json``,
     ``qualifying_pairs.json``, ``monomers/``, ``contacts/``, ``docking/``,
     ``manifest.json``, ``summary.md``

Per-pair failures are isolated (recorded in the manifest, run continues). The
run is resumable: PPI scores, BOLTZ2 models, contact txt, and HADDOCK3 top
models are all reused when present.

Settings (``ctx.settings``; --set > pipeline step > .pifbif.yaml > defaults):
  input_dir        input folder (default: from the batch manifest)
  ppi_threshold    keep pairs scoring strictly above this (default 0.95)
  n_gpus / gpu_ids PPI batch GPU workers / ids
  boltz_devices / boltz_gpu / recycling_steps   BOLTZ2
  contact_n_cpu / contact_gpu_id                PPLM-Contact (cpu default)
  ncores / sampling / nemsteps / kncs / top_clusters / top_models
                                 HADDOCK3 (high defaults)
  contact_prob_cutoff / max_restraints          contact-restraint filtering
  top_models_export  top models copied to the output folder (default 3)
   msa_precompute ("true")     fill the per-protein MSA cache (HHblits)
                         before any BOLTZ2 / contact run (1.5)
   precompute_n_cpu / precompute_parallel
                         cores per HHblits search / parallel searches
"""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
import time
from datetime import UTC, datetime
from pathlib import Path

from pifbif import msa_cache, msa_precompute, reuse
from pifbif.models import ProteinRecord, ProvenanceEntry
from pifbif.plugins.base import PluginContext, PluginKind, PluginResult
from pifbif.plugins.heavy_base import PLUGINS_ROOT, HeavyChainBase

log = logging.getLogger("pifbif.effector_scanner")


class EffectorScannerPlugin(HeavyChainBase):
    name = "effector_scanner"
    version = "0.1.0"
    kind = PluginKind.HEAVY
    requires_gpu = True
    default = False
    module = "pifbif.plugins.effector_scanner"

    DEFAULTS = {
        # Keep only high-confidence PPI pairs (the user's 0.95 bar).
        "ppi_threshold": 0.95,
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
        # High HADDOCK3 settings (validated in the benchmark oracle run).
        "ncores": 8,
        "sampling": 1000,
        "nemsteps": 200,
        "kncs": 1.0,
        "top_clusters": 1000,
        "top_models": 10,
        # Low cutoff so the restraints actually use PPLM-Contact predictions.
        "contact_prob_cutoff": 0.05,
        "max_restraints": 20,
        "top_models_export": 3,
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
    }

    # ------------------------------------------------------------------
    # stages
    # ------------------------------------------------------------------

    def _input_dir(self, ctx: PluginContext, batch_id: str,
                   settings: dict) -> str | None:
        """Resolve the input folder: batch manifest (effector-gather) wins,
        then the ``input_dir`` setting."""
        manifest_path = (ctx.cache_dir / "records" / "batches" / f"{batch_id}.json")
        if manifest_path.exists():
            try:
                m = json.loads(manifest_path.read_text())
            except (json.JSONDecodeError, OSError):
                m = {}
            if m.get("input_dir"):
                return str(m["input_dir"])
        v = settings.get("input_dir")
        return str(v) if v else None

    def _ppi_scan(self, ctx: PluginContext, effectors: list[ProteinRecord],
                  genomes: list[ProteinRecord], work_root: Path,
                  logs_root: Path, settings: dict) -> dict:
        """Run a PPLM PPI scan over every effector x genome pair.

        Returns ``{f"{eff_id}__{gen_id}": score}``. Reuses an existing
        ``ppi/ppi_scores.json`` only when its ``pairs.sha256`` matches the
        current pair set (resumability).
        """
        ppi_dir = work_root / "ppi"
        ppi_dir.mkdir(parents=True, exist_ok=True)
        pairs = [
            {"a": e.record_id, "b": g.record_id,
             "seq_a": e.sequence.seq, "seq_b": g.sequence.seq}
            for e in effectors for g in genomes
        ]
        pairs_path = ppi_dir / "pairs.json"
        pairs_bytes = json.dumps(pairs).encode()
        pairs_path.write_bytes(pairs_bytes)
        pairs_hash = hashlib.sha256(pairs_bytes).hexdigest()
        scores_path = ppi_dir / "ppi_scores.json"
        hash_path = ppi_dir / "pairs.sha256"
        if scores_path.exists() and hash_path.exists():
            if hash_path.read_text().strip() == pairs_hash:
                ctx.log.info("effector_scanner [ppi_scan]: reusing %s "
                             "(pairs hash matches)", scores_path)
                scores = json.loads(scores_path.read_text())
                return {f"{s['a']}__{s['b']}": s["score"] for s in scores}
            ctx.log.warning("effector_scanner [ppi_scan]: pair set changed "
                            "(hash mismatch); re-running PPI scan")
        cmd = [
            "conda", "run", "--no-capture-output", "-n", self._env(ctx, "pplm", "PPLM"),
            "python", str(PLUGINS_ROOT / "pplm" / "ppi_batch.py"), "score",
            str(pairs_path), str(ppi_dir),
            "--n_gpus", str(settings.get("n_gpus", 2)),
            "--gpu_ids", str(settings.get("gpu_ids", "0,1")),
        ]
        self._run_cmd(ctx, cmd, "ppi_scan", log_path=logs_root / "ppi_scan.log",
                      timeout=float(settings.get("ppi_scan_timeout", 0)) or None)
        scores = json.loads(scores_path.read_text())
        # Written only after a successful scan: doubles as the completion
        # marker (a partial ppi_scores.json without it is re-run on resume).
        hash_path.write_text(pairs_hash)
        return {f"{s['a']}__{s['b']}": s["score"] for s in scores}

    def _run_pair(self, ctx: PluginContext, eff: ProteinRecord,
                  gen: ProteinRecord, score: float, settings: dict,
                  work_root: Path, logs_root: Path,
                  pairs: list[tuple[ProteinRecord, ProteinRecord, float]]
                  ) -> tuple[dict, set[str]]:
        """BOLTZ2 -> PPLM-Contact -> HADDOCK3 (restrained) for one pair.

        The genome protein is the docking receptor (usually the larger
        host protein); the effector is the ligand. Returns ``(result,
        recomputed)`` where ``recomputed`` holds the record_ids of monomer
        models that were rebuilt in this call (a cached MSA became
        available, 1.5) — every other pair using one of those proteins has
        stale contact/docking artifacts and must be re-run (``run()``
        queues them).
        """
        pair_id = f"{eff.record_id}__{gen.record_id}"
        pair_dir = work_root / "pairs" / pair_id
        logs = logs_root / pair_id
        logs.mkdir(parents=True, exist_ok=True)

        result: dict = {
            "pair": pair_id,
            "effector": eff.record_id,
            "genome": gen.record_id,
            "ppi_score": score,
            "status": "ok",
            "error": None,
            "stages": {},
            "docking": {},
        }

        # Stage 1: BOLTZ2 monomers (per unique protein, reused across pairs).
        # Monomer models are shared across pairs, so when one is recomputed
        # (a cached MSA became available, 1.5) the contact/docking of EVERY
        # pair using it is stale and is removed here.
        recomputed: set[str] = set()

        def pair_dirs(rec_id: str) -> tuple[Path, ...]:
            return tuple(
                work_root / "pairs" / f"{e.record_id}__{g.record_id}" / sub
                for e, g, _s in pairs
                if rec_id in (e.record_id, g.record_id)
                for sub in ("contact", "haddock3"))

        pdb_eff, msa_eff, rec_eff = self._boltz(
            ctx, eff.sequence.seq, work_root / "monomers" / eff.record_id,
            settings, f"boltz {eff.record_id}", logs / "boltz_effector.log",
            invalidate=pair_dirs(eff.record_id))
        if rec_eff:
            recomputed.add(eff.record_id)
        pdb_gen, msa_gen, rec_gen = self._boltz(
            ctx, gen.sequence.seq, work_root / "monomers" / gen.record_id,
            settings, f"boltz {gen.record_id}", logs / "boltz_genome.log",
            invalidate=pair_dirs(gen.record_id))
        if rec_gen:
            recomputed.add(gen.record_id)
        result["stages"]["monomers"] = {"effector": str(pdb_eff), "genome": str(pdb_gen)}
        result["msa_source"] = {"effector": msa_eff, "genome": msa_gen}

        # Stage 2: PPLM-Contact (reuse guard).
        contact_dir = pair_dir / "contact"
        existing = sorted(contact_dir.glob("*.pred_contact.txt")) if contact_dir.exists() else []
        if existing and reuse.is_complete(contact_dir):
            contact_txt = existing[0]
            ctx.log.info("effector_scanner [%s]: reusing contact %s",
                         pair_id, contact_txt)
        else:
            contact_txt = self._contact(ctx, pdb_eff, pdb_gen, contact_dir,
                                        settings, logs / "contact.log")
        result["stages"]["contact"] = str(contact_txt)

        # Stage 3: HADDOCK3 restrained docking (reuse guard: top models).
        dock_dir = pair_dir / "haddock3"
        run_dir = self._haddock3_run_dir(dock_dir)
        top = self._top_models(run_dir, settings["top_models_export"])
        if not top or not reuse.is_complete(dock_dir):
            self._haddock3(ctx, receptor=pdb_gen, ligand=pdb_eff,
                           restraints=contact_txt, workdir=dock_dir,
                           settings=settings)
            self._copy_haddock3_log(dock_dir, logs / "haddock3_restrained.log")
            top = self._top_models(run_dir, settings["top_models_export"])
            if not top:
                raise RuntimeError("haddock3: no top models under "
                                   f"{self._haddock3_run_dir(dock_dir)}")
            reuse.write_done(dock_dir, top)
        result["docking"]["restrained"] = [str(p) for p in top]
        return result, recomputed

    # ------------------------------------------------------------------
    # main
    # ------------------------------------------------------------------

    def run(self, record: ProteinRecord, ctx: PluginContext) -> PluginResult:
        start = time.monotonic()
        records = ctx.records or [record]
        settings = {**self.DEFAULTS, **ctx.settings}
        batch_id = str(ctx.settings.get("batch_id") or record.record_id)

        input_dir = self._input_dir(ctx, batch_id, settings)
        if input_dir is None:
            return PluginResult(
                status="error",
                error="no input_dir (run `pifbif effector-gather <folder>` first, "
                      "or pass --set input_dir=<folder>)",
            )

        work_root = ctx.cache_dir / "work" / f"batch_{batch_id}" / "effector_scanner"
        logs_root = work_root / "logs"
        work_root.mkdir(parents=True, exist_ok=True)
        logs_root.mkdir(parents=True, exist_ok=True)
        output_root = Path(input_dir) / "output"

        effectors: list[ProteinRecord] = []
        genomes: list[ProteinRecord] = []
        for rec in records:
            es = rec.flags.get("effector_scanner")
            if not es:
                continue
            if es.get("role") == "effector":
                effectors.append(rec)
            elif es.get("role") == "genome":
                genomes.append(rec)
            else:
                ctx.log.warning("effector_scanner: unknown role %r for %s",
                                es.get("role"), rec.record_id)
        if not effectors or not genomes:
            return PluginResult(
                status="error",
                error=f"batch needs both effectors and genome proteins "
                      f"(got {len(effectors)} effectors, {len(genomes)} genome)",
            )

        manifest: dict = {
            "batch_id": batch_id,
            "pipeline": "Effector_scanner1",
            "created_at": datetime.now(UTC).isoformat(),
            "input_dir": str(input_dir),
            "n_effectors": len(effectors),
            "n_genome": len(genomes),
            "n_pairs_scanned": len(effectors) * len(genomes),
            "ppi_threshold": settings["ppi_threshold"],
            "settings": {k: settings[k] for k in (
                "ppi_threshold", "n_gpus", "gpu_ids", "ncores", "sampling",
                "nemsteps", "contact_prob_cutoff", "max_restraints",
                "top_models_export")},
            "entries": [],
        }

        # Stage 1: PPI scan (one batch-level GPU job).
        ppi_scores = self._ppi_scan(ctx, effectors, genomes, work_root,
                                    logs_root, settings)

        # Stage 2: filter pairs strictly above the threshold.
        threshold = float(settings["ppi_threshold"])
        qualifying = [
            (e, g, ppi_scores[f"{e.record_id}__{g.record_id}"])
            for e in effectors for g in genomes
            if f"{e.record_id}__{g.record_id}" in ppi_scores
            and ppi_scores[f"{e.record_id}__{g.record_id}"] > threshold
        ]
        qualifying.sort(key=lambda t: t[2], reverse=True)
        manifest["n_qualifying_pairs"] = len(qualifying)
        ctx.log.info("effector_scanner: %d/%d pairs above %.2f",
                     len(qualifying), len(effectors) * len(genomes), threshold)

        # Stage 2.5: MSA precompute pass (1.5): fill the per-protein MSA
        # cache before any BOLTZ2 / contact run, so the whole run is
        # MSA-consistent (every BOLTZ2 model is built from a real MSA and
        # the contact stage skips HHblits).
        if (msa_cache.enabled(settings)
                and str(settings.get("msa_precompute", "true")).strip().lower()
                not in ("0", "false", "no", "off")):
            all_seqs: dict[str, str] = {}
            for eff, gen, _s in qualifying:
                for rec in (eff, gen):
                    if rec.sequence and rec.sequence.seq:
                        all_seqs[rec.record_id] = rec.sequence.seq
            if all_seqs:
                db_prefixes = msa_precompute.msa_db_prefixes(settings)
                results = msa_precompute.precompute(
                    ctx.cache_dir, all_seqs, db_prefixes,
                    msa_precompute.default_hhblits(),
                    n_cpu=int(settings.get("precompute_n_cpu", 8)),
                    parallel=int(settings.get("precompute_parallel", 4)),
                    max_cores=int(settings.get("precompute_max_cores", 16)),
                    timeout=float(settings.get("precompute_timeout", 3600.0)))
                n_new = sum(1 for v in results.values() if v == "new")
                n_cached = sum(1 for v in results.values() if v == "cached")
                n_err = sum(1 for v in results.values()
                           if v.startswith("error"))
                ctx.log.info(
                    "effector_scanner: MSA precompute: %d new, %d cached, "
                    "%d errors (%d unique sequences)",
                    n_new, n_cached, n_err, len(set(all_seqs.values())))

        # Stage 3: per qualifying pair (failures isolated).
        processed: list[tuple[ProteinRecord, ProteinRecord, float]] = []
        redo: list[tuple[ProteinRecord, ProteinRecord, float]] = []
        redo_ids: set[str] = set()
        for eff, gen, score in qualifying:
            pair_id = f"{eff.record_id}__{gen.record_id}"
            ctx.log.info("effector_scanner pair %s (PPI %.4f)", pair_id, score)
            try:
                result, recomputed = self._run_pair(
                    ctx, eff, gen, score, settings, work_root, logs_root,
                    qualifying)
            except Exception as exc:
                ctx.log.error("effector_scanner pair %s failed: %s", pair_id, exc)
                result, recomputed = (
                    {"pair": pair_id, "effector": eff.record_id,
                     "genome": gen.record_id, "ppi_score": score,
                     "status": "error", "error": str(exc),
                     "stages": {}, "docking": {}}, set())
            manifest["entries"].append(result)
            for rec in (eff, gen):
                rec.add_provenance(ProvenanceEntry(
                    source="effector_scanner", status=result["status"],
                    error=result.get("error"),
                    fetched_at=datetime.now(UTC)))
            processed.append((eff, gen, score))
            # Pairs already processed that share a recomputed monomer are
            # stale: their contact/docking were removed and must be re-run.
            for p in processed[:-1]:
                pid = f"{p[0].record_id}__{p[1].record_id}"
                if pid not in redo_ids and (
                        p[0].record_id in recomputed
                        or p[1].record_id in recomputed):
                    redo_ids.add(pid)
                    redo.append(p)

        # Pairs invalidated by a shared-monomer recompute (1.5): re-run them.
        # Their monomers are now cached-MSA models, so no further recomputes
        # cascade from this pass.
        for eff, gen, score in redo:
            pair_id = f"{eff.record_id}__{gen.record_id}"
            ctx.log.info("effector_scanner: re-running pair %s "
                         "(shared monomer recomputed)", pair_id)
            try:
                result, _recomputed = self._run_pair(
                    ctx, eff, gen, score, settings, work_root, logs_root,
                    qualifying)
            except Exception as exc:
                ctx.log.error("effector_scanner pair %s re-run failed: %s",
                              pair_id, exc)
                result = {"pair": pair_id, "effector": eff.record_id,
                          "genome": gen.record_id, "ppi_score": score,
                          "status": "error", "error": str(exc),
                          "stages": {}, "docking": {}}
            for i, e in enumerate(manifest["entries"]):
                if e.get("pair") == pair_id:
                    manifest["entries"][i] = result
                    break
            for rec in (eff, gen):
                rec.add_provenance(ProvenanceEntry(
                    source="effector_scanner", status=result["status"],
                    error=result.get("error"),
                    fetched_at=datetime.now(UTC)))

        self._export(ctx, output_root, manifest, work_root)

        ok = sum(1 for e in manifest["entries"] if e["status"] == "ok")
        duration = time.monotonic() - start
        if ok == 0 and manifest["entries"]:
            return PluginResult(
                status="error",
                error=f"all {len(manifest['entries'])} qualifying pairs failed (see manifest)",
                duration=duration,
            )
        return PluginResult(
            status="ok",
            data={"n_qualifying": len(manifest["entries"]), "n_ok": ok,
                  "n_failed": len(manifest["entries"]) - ok,
                  "exports": str(output_root)},
            artifacts=[str(output_root)],
            duration=duration,
        )

    # ------------------------------------------------------------------
    # exports
    # ------------------------------------------------------------------

    def _export(self, ctx: PluginContext, output_root: Path, manifest: dict,
                work_root: Path) -> None:
        """Copy the scientifically relevant outputs to ``<input_dir>/output/``."""
        output_root.mkdir(parents=True, exist_ok=True)

        # Full PPI score table (all pairs, sorted by score desc).
        ppi_path = work_root / "ppi" / "ppi_scores.json"
        if ppi_path.exists():
            scores = json.loads(ppi_path.read_text())
            scores.sort(key=lambda s: s["score"], reverse=True)
            (output_root / "ppi_scores.json").write_text(json.dumps(scores, indent=2))

        # Qualifying pairs.
        (output_root / "qualifying_pairs.json").write_text(json.dumps(
            [{"pair": e["pair"], "effector": e.get("effector"),
              "genome": e.get("genome"), "ppi_score": e.get("ppi_score"),
              "status": e["status"]}
             for e in manifest["entries"]], indent=2))

        # Monomer PDBs (one per unique protein; layout mirrors _boltz:
        # monomers/<protein_id>/<boltz_dir>/predictions/<name>/<model>.pdb).
        mon_root = work_root / "monomers"
        if mon_root.exists():
            for mon_dir in sorted(p for p in mon_root.iterdir() if p.is_dir()):
                for pdb in sorted(mon_dir.glob("*/predictions/*/*_model_0.pdb")):
                    out_mons = output_root / "monomers"
                    out_mons.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(pdb, out_mons / f"{mon_dir.name}.pdb")

        # Contact predictions (one txt per pair).
        for e in manifest["entries"]:
            src = e.get("stages", {}).get("contact")
            if src and Path(src).exists():
                out_contacts = output_root / "contacts"
                out_contacts.mkdir(parents=True, exist_ok=True)
                shutil.copy2(src, out_contacts / f"{e['pair']}.pred_contact.txt")

        # Docking top models (per pair) + the HADDOCK3 run log.
        for e in manifest["entries"]:
            models = e.get("docking", {}).get("restrained") or []
            d = output_root / "docking" / e["pair"]
            wrote = False
            for i, m in enumerate(models, start=1):
                if Path(m).exists():
                    d.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(m, d / f"top{i}_model.pdb")
                    wrote = True
            log_src = work_root / "logs" / e["pair"] / "haddock3_restrained.log"
            if log_src.exists():
                d.mkdir(parents=True, exist_ok=True)
                shutil.copy2(log_src, d / "haddock3.log")
                wrote = True
            if not wrote:
                d.mkdir(parents=True, exist_ok=True)
                (d / "status.txt").write_text(
                    f"status: {e['status']}\nerror: {e.get('error') or '-'}\n")

        # Manifest + summary.
        (output_root / "manifest.json").write_text(json.dumps(manifest, indent=2))
        (output_root / "summary.md").write_text(self._summary_md(manifest))
        ctx.log.info("effector_scanner outputs written to %s", output_root)

    @staticmethod
    def _summary_md(manifest: dict) -> str:
        lines = [
            f"# Effector_scanner1 — batch {manifest['batch_id']}",
            "",
            f"- input folder: {manifest['input_dir']}",
            f"- effectors: {manifest['n_effectors']}   genome proteins: {manifest['n_genome']}",
            f"- pairs scanned: {manifest['n_pairs_scanned']}",
            f"- PPI threshold: {manifest['ppi_threshold']}  "
            f"(kept {manifest.get('n_qualifying_pairs', 0)} pairs)",
            f"- settings: {manifest['settings']}",
            "",
            "## Qualifying pairs (PPI score desc; restrained HADDOCK3 docking)",
            "",
            "| pair | effector | genome | PPI | status | top models |",
            "|---|---|---|---|---|---|",
        ]
        for e in manifest["entries"]:
            n = len(e.get("docking", {}).get("restrained") or [])
            score = e.get("ppi_score")
            score_s = f"{score:.4f}" if isinstance(score, (int, float)) else "-"
            lines.append(
                f"| {e['pair']} | {e.get('effector', '')} | {e.get('genome', '')} "
                f"| {score_s} | {e['status']} | {n} |"
            )
        lines += [
            "",
            "Outputs: `ppi_scores.json`, `qualifying_pairs.json`, `monomers/`, "
            "`contacts/`, `docking/`, `manifest.json`.",
        ]
        return "\n".join(lines) + "\n"
