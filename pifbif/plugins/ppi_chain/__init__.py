"""ppi_chain — PPI-driven structure pipeline orchestrator (in-process).

The single step of the batch pipeline ``pipeline1``. Operates on the whole
record batch (``ctx.records``):

  1. PPLM all×all PPI scan (``pplm/ppi_batch.py``, sharded across GPUs)
  2. keep pairs with PPI likelihood > ``ppi_threshold`` (default 0.8)
  3. per kept pair:
       - BOLTZ2 monomer A, monomer B, and the A+B dimer
       - PPLM-Contact on the two monomer PDBs -> predicted interface contacts
       - HADDOCK3 on the monomer pair, biased by the contact restraints
         (run through the universal adapter)
       - HADDOCK3 refinement of the BOLTZ dimer (its chains A/B)
  4. exports to ``exports/<batch_id>/pipeline1/``

Per-pair failures are isolated (recorded in the manifest, run continues);
a stage-level failure (PPI scan) fails the step. Zero kept pairs is a
valid outcome: the step succeeds with ``n_kept_pairs=0`` and the manifest
still lists all PPI scores (lower ``ppi_threshold`` to relax the cutoff).

Per-stage subprocess output is written to
``cache/work/batch_<batch_id>/pipeline1/logs/<pair>/<stage>.log`` (plus
``logs/ppi_scan.log`` for the batch-level scan) so every step is findable
afterward. The final manifest goes to ``exports/<batch_id>/pipeline1/``.

Settings (``ctx.settings``; --set > pipeline step > .pifbif.yaml > defaults):
  ppi_threshold    (0.8)    PPI likelihood cutoff (strictly greater)
  n_gpus           (2)      PPI batch GPU workers
  gpu_ids          ("0,1")  PPI batch GPU ids
  boltz_devices    (1)      BOLTZ2 --devices (device COUNT, not an index)
  boltz_gpu        (auto)   GPU index for BOLTZ2 (CUDA_VISIBLE_DEVICES);
                             "auto" = GPU with most free memory (nvidia-smi)
  recycling_steps  (3)      BOLTZ2 --recycling_steps
  contact_n_cpu    (4)      PPLM-Contact --n_cpu
  contact_gpu_id   (cpu)    PPLM-Contact device: "cpu" (default; the GPU
                             forward peaks at ~30 GiB, which shared GPUs
                             cannot reliably free), "auto" (GPU with most
                             free memory), or an explicit GPU index
  haddock3_*       forwarded to the haddock3 adapter (ncores, sampling,
                   nemsteps, kncs, top_clusters, top_models,
                   contact_prob_cutoff, max_restraints)
"""

from __future__ import annotations

import json
import logging
import time
from datetime import UTC, datetime
from pathlib import Path

from pifbif import msa_cache, msa_precompute
from pifbif.models import ProteinRecord, ProvenanceEntry
from pifbif.plugins.base import PluginContext, PluginKind, PluginResult
from pifbif.plugins.heavy_base import PLUGINS_ROOT, HeavyChainBase

log = logging.getLogger("pifbif.ppi_chain")


class PpiChainPlugin(HeavyChainBase):
    name = "ppi_chain"
    version = "0.1.0"
    kind = PluginKind.HEAVY
    requires_gpu = True
    default = False
    module = "pifbif.plugins.ppi_chain"

    DEFAULTS = {
        "ppi_threshold": 0.8,
        "n_gpus": 2,
        "gpu_ids": "0,1",
        # Bound the batch-level PPI scan so a stuck GPU job fails the run
        # instead of hanging the whole batch forever (0 = no timeout).
        "ppi_scan_timeout": 14400,
        "boltz_devices": 1,
        "boltz_gpu": "auto",
        "recycling_steps": 3,
        "contact_n_cpu": 4,
        # The PPLM-Contact forward peaks at ~30 GiB on GPU; shared GPUs
        # cannot reliably free that, so the default is a CPU forward
        # (fast on many-core nodes; the PPLM attention step is CPU anyway).
        # "auto" or an int pins a GPU instead (auto = most free memory).
        "contact_gpu_id": "cpu",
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
    # helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _split_dimer(dimer_pdb: Path, out_dir: Path) -> tuple[Path, Path]:
        """Split a two-chain PDB into (chain1, chain2) files, in order of
        first appearance (BOLTZ dimers carry chains A and B)."""
        out_dir.mkdir(parents=True, exist_ok=True)
        chains: list[str] = []
        with dimer_pdb.open() as fh:
            for line in fh:
                if line[:6] in ("ATOM  ", "HETATM"):
                    c = line[21]
                    if c and c not in chains:
                        chains.append(c)
        if len(chains) < 2:
            raise RuntimeError(
                f"dimer {dimer_pdb.name} has <2 chains (found {chains})"
            )
        paths = {c: out_dir / f"{dimer_pdb.stem}_chain_{c}.pdb" for c in chains[:2]}
        buffers = {c: [] for c in chains[:2]}
        with dimer_pdb.open() as fh:
            for line in fh:
                if line[:6] in ("ATOM  ", "HETATM") and line[21] in buffers:
                    buffers[line[21]].append(line)
                elif line.startswith("ENDMDL") or line.startswith("END"):
                    continue
                else:
                    for c in buffers:
                        buffers[c].append(line)
        for c, buf in buffers.items():
            paths[c].write_text("".join(buf))
        return paths[chains[0]], paths[chains[1]]

    # ------------------------------------------------------------------
    # main
    # ------------------------------------------------------------------

    def run(self, record: ProteinRecord, ctx: PluginContext) -> PluginResult:
        start = time.monotonic()
        records = ctx.records or [record]
        settings = {**self.DEFAULTS, **ctx.settings}
        batch_id = str(ctx.settings.get("batch_id") or record.record_id)
        work_root = ctx.cache_dir / "work" / f"batch_{batch_id}" / "pipeline1"
        export_root = ctx.exports_dir / batch_id / "pipeline1"
        logs_root = work_root / "logs"
        logs_root.mkdir(parents=True, exist_ok=True)

        by_id = {r.record_id: r for r in records}
        seqs = [
            (r.record_id, r.sequence.seq)
            for r in records
            if r.sequence and r.sequence.seq
        ]
        if len(seqs) < 2:
            return PluginResult(
                status="error",
                error=f"batch needs >= 2 records with sequences (have {len(seqs)})",
                duration=time.monotonic() - start,
            )

        manifest: dict = {
            "batch_id": batch_id,
            "pipeline": "pipeline1",
            "created_at": datetime.now(UTC).isoformat(),
            "n_proteins": len(records),
            "n_proteins_with_sequence": len(seqs),
            "ppi_threshold": float(settings["ppi_threshold"]),
            "n_pairs": 0,
            "ppi_scores": [],
            "kept_pairs": [],
            "pair_results": [],
        }

        # -- stage 1: PPI all×all ------------------------------------------
        pairs = [
            {"a": seqs[i][0], "b": seqs[j][0],
             "seq_a": seqs[i][1], "seq_b": seqs[j][1]}
            for i in range(len(seqs))
            for j in range(i + 1, len(seqs))
        ]
        manifest["n_pairs"] = len(pairs)
        ppi_dir = work_root / "ppi"
        ppi_dir.mkdir(parents=True, exist_ok=True)
        pairs_path = ppi_dir / "pairs.json"
        pairs_path.write_text(json.dumps(pairs))

        ppi_start = time.monotonic()
        try:
            cmd = [
                "conda", "run", "--no-capture-output", "-n", self._env(ctx, "pplm", "PPLM"),
                "python", str(PLUGINS_ROOT / "pplm" / "ppi_batch.py"), "score",
                str(pairs_path), str(ppi_dir),
                "--n_gpus", str(settings["n_gpus"]),
                "--gpu_ids", str(settings["gpu_ids"]),
            ]
            self._run_cmd(ctx, cmd, "ppi_scan",
                         log_path=logs_root / "ppi_scan.log",
                         timeout=float(settings.get("ppi_scan_timeout", 0)) or None)
            scores = json.loads((ppi_dir / "ppi_scores.json").read_text())
        except Exception as exc:
            record.add_provenance(ProvenanceEntry(
                source="ppi_scan", status="error", error=str(exc),
                fetched_at=datetime.now(UTC),
                duration=round(time.monotonic() - ppi_start, 3),
            ))
            return PluginResult(status="error", error=f"ppi_scan: {exc}",
                                duration=time.monotonic() - start)
        ppi_duration = round(time.monotonic() - ppi_start, 3)
        record.add_provenance(ProvenanceEntry(
            source="ppi_scan", status="ok",
            version="1.0.0",
            fetched_at=datetime.now(UTC),
            duration=ppi_duration,
            command="ppi_batch.py score (see cache/work for pairs.json)",
        ))
        manifest["ppi_scores"] = scores

        # -- stage 2: filter -----------------------------------------------
        threshold = float(settings["ppi_threshold"])
        kept = [s for s in scores if s["score"] > threshold]
        manifest["kept_pairs"] = kept
        if not kept:
            self._export(ctx, export_root, manifest)
            return PluginResult(
                status="ok",
                data={"n_kept_pairs": 0,
                      "message": f"no pairs above ppi_threshold={threshold}"},
                artifacts=[],
                duration=time.monotonic() - start,
            )

        # -- stage 2.5: MSA precompute pass (1.5) --------------------------
        # Fill the per-protein MSA cache before any BOLTZ2 / contact run,
        # so the whole run is MSA-consistent (every BOLTZ2 model is built
        # from a real MSA and the contact stage skips HHblits).
        if (msa_cache.enabled(settings)
                and str(settings.get("msa_precompute", "true")).strip().lower()
                not in ("0", "false", "no", "off")):
            kept_seqs: dict[str, str] = {}
            for s in kept:
                for rid in (s["a"], s["b"]):
                    rec = by_id[rid]
                    if rec.sequence and rec.sequence.seq:
                        kept_seqs[rid] = rec.sequence.seq
            if kept_seqs:
                db_prefixes = msa_precompute.msa_db_prefixes(settings)
                results = msa_precompute.precompute(
                    ctx.cache_dir, kept_seqs, db_prefixes,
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
                    "ppi_chain: MSA precompute: %d new, %d cached, "
                    "%d errors (%d unique sequences)",
                    n_new, n_cached, n_err, len(set(kept_seqs.values())))

        # -- stage 3: per kept pair ----------------------------------------
        pair_results = []
        for k, s in enumerate(kept, start=1):
            pair_id = f"{s['a']}__{s['b']}"
            pair_dir = work_root / "pairs" / pair_id
            logs = logs_root / pair_id
            logs.mkdir(parents=True, exist_ok=True)
            rec_a, rec_b = by_id[s["a"]], by_id[s["b"]]
            entry = {"pair": pair_id, "a": s["a"], "b": s["b"],
                     "ppi_score": s["score"], "status": "ok", "error": None,
                     "artifacts": {}}
            ctx.log.info("ppi_chain pair %d/%d: %s (score %.4f)",
                         k, len(kept), pair_id, s["score"])
            try:
                # If a monomer/dimer is recomputed (a cached MSA became
                # available), the downstream dirs derived from it are stale
                # and are removed (they re-run below). h3_dim depends on
                # BOTH the contact and the dimer split, so it is in both sets.
                mono_invalid = (pair_dir / "contact",
                                work_root / "haddock3" / f"{pair_id}_monomers",
                                work_root / "haddock3" / f"{pair_id}_dimer")
                mon_a, _, _ = self._boltz(ctx, rec_a.sequence.seq,
                                          pair_dir / "boltz_monomer_a", settings,
                                          f"boltz_monomer_a[{pair_id}]",
                                          log_path=logs / "boltz_monomer_a.log",
                                          invalidate=mono_invalid)
                mon_b, _, _ = self._boltz(ctx, rec_b.sequence.seq,
                                          pair_dir / "boltz_monomer_b", settings,
                                          f"boltz_monomer_b[{pair_id}]",
                                          log_path=logs / "boltz_monomer_b.log",
                                          invalidate=mono_invalid)
                dimer, _, _ = self._boltz_dimer(ctx, rec_a.sequence.seq,
                                                rec_b.sequence.seq,
                                                pair_dir / "boltz_dimer", settings,
                                                f"boltz_dimer[{pair_id}]",
                                                log_path=logs / "boltz_dimer.log",
                                                invalidate=(pair_dir / "dimer_split",
                                                            work_root / "haddock3" / f"{pair_id}_dimer"))
                contact_txt = self._contact(ctx, mon_a, mon_b,
                                            pair_dir / "contact", settings,
                                            log_path=logs / "contact.log")

                h3_mono_dir = work_root / "haddock3" / f"{pair_id}_monomers"
                self._haddock3(
                    ctx, mon_a, mon_b, contact_txt, h3_mono_dir, settings,
                )
                self._copy_haddock3_log(h3_mono_dir, logs / "haddock3_monomers.log")
                dimer_a, dimer_b = self._split_dimer(dimer, pair_dir / "dimer_split")
                h3_dim_dir = work_root / "haddock3" / f"{pair_id}_dimer"
                self._haddock3(
                    ctx, dimer_a, dimer_b, contact_txt, h3_dim_dir, settings,
                )
                self._copy_haddock3_log(h3_dim_dir, logs / "haddock3_dimer.log")

                entry["artifacts"] = {
                    "monomer_a": str(mon_a),
                    "monomer_b": str(mon_b),
                    "dimer": str(dimer),
                    "contacts": str(contact_txt),
                }
            except Exception as exc:
                entry["status"] = "error"
                entry["error"] = str(exc)
                ctx.log.error("ppi_chain pair %s failed: %s", pair_id, exc)
            pair_results.append(entry)
            # Provenance on both records of the pair.
            for rec in (rec_a, rec_b):
                rec.add_provenance(ProvenanceEntry(
                    source="ppi_chain",
                    status=entry["status"],
                    error=entry["error"],
                    fetched_at=datetime.now(UTC),
                ))

        manifest["pair_results"] = pair_results
        ok_pairs = [p for p in pair_results if p["status"] == "ok"]
        self._export(ctx, export_root, manifest)

        if not ok_pairs:
            return PluginResult(
                status="error",
                error=f"all {len(pair_results)} kept pairs failed (see manifest)",
                duration=time.monotonic() - start,
            )
        return PluginResult(
            status="ok",
            data={
                "n_kept_pairs": len(kept),
                "n_pairs_ok": len(ok_pairs),
                "n_pairs_failed": len(pair_results) - len(ok_pairs),
                "exports": str(export_root),
            },
            artifacts=[str(export_root)],
            duration=time.monotonic() - start,
        )

    # ------------------------------------------------------------------
    # exports
    # ------------------------------------------------------------------

    def _export(self, ctx: PluginContext, export_root: Path, manifest: dict) -> None:
        """Write exports/<batch_id>/pipeline1/: manifest, scores, summary,
        per-pair artifacts (structures, contacts, top HADDOCK3 models)."""
        import shutil

        export_root.mkdir(parents=True, exist_ok=True)
        work_root = ctx.cache_dir / "work" / f"batch_{manifest['batch_id']}" / "pipeline1"

        # ppi_scores.csv (all pairs)
        csv_lines = ["a,b,score"]
        for s in manifest["ppi_scores"]:
            csv_lines.append(f"{s['a']},{s['b']},{s['score']:.6f}")
        (export_root / "ppi_scores.csv").write_text("\n".join(csv_lines) + "\n")

        # per-pair artifacts
        for entry in manifest.get("pair_results", []):
            pair_id = entry["pair"]
            pair_export = export_root / "pairs" / pair_id
            pair_export.mkdir(parents=True, exist_ok=True)
            arts = entry.get("artifacts", {})
            copies = {
                "monomer_a.pdb": arts.get("monomer_a"),
                "monomer_b.pdb": arts.get("monomer_b"),
                "dimer.pdb": arts.get("dimer"),
                "pplm_contacts.txt": arts.get("contacts"),
            }
            for name, src in copies.items():
                if src and Path(src).exists():
                    shutil.copy2(src, pair_export / name)
            # top HADDOCK3 models from each run's workdir output
            for label, h3_workdir in (
                ("haddock3_monomers", work_root / "haddock3" / f"{pair_id}_monomers"),
                ("haddock3_dimer", work_root / "haddock3" / f"{pair_id}_dimer"),
            ):
                h3_dir = self._haddock3_run_dir(h3_workdir)
                if h3_dir.exists():
                    for m in self._top_models(h3_dir, n=3):
                        dst = pair_export / label
                        dst.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(str(m), dst / m.name)

        # manifest + summary
        (export_root / "manifest.json").write_text(json.dumps(manifest, indent=2))
        ok_pairs = [p for p in manifest.get("pair_results", []) if p["status"] == "ok"]
        lines = [
            f"# pipeline1 — batch {manifest['batch_id']}",
            "",
            f"- proteins: {manifest['n_proteins']} (with sequence: {manifest['n_proteins_with_sequence']})",
            f"- PPI pairs scanned: {manifest['n_pairs']}",
            f"- PPI threshold: > {manifest['ppi_threshold']}",
            f"- pairs kept: {len(manifest['kept_pairs'])}",
            f"- pairs completed: {len(ok_pairs)} / {len(manifest.get('pair_results', []))}",
            "",
            "## Kept pairs",
            "",
            "| pair | PPI score | status |",
            "|---|---|---|",
        ]
        for p in manifest.get("pair_results", []):
            lines.append(f"| {p['pair']} | {p['ppi_score']:.4f} | {p['status']} |")
        (export_root / "summary.md").write_text("\n".join(lines) + "\n")
        ctx.log.info("ppi_chain exports written to %s", export_root)
