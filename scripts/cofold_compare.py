#!/usr/bin/env python
"""A/B/C co-folding comparison for the validation complexes.

Head-to-head comparison of three strategies on the SAME validation
complexes (the ``effector_validation`` track: effector-host complexes plus
plant-plant complexes, all with an experimentally derived reference at
< 3.5 A resolution) against the SAME crystal reference:

  A (baseline)        : BOLTZ2 monomers (receptor + ligand) -> PPLM-Contact
                        -> HADDOCK3 oracle docking -> caprieval
  B (co-fold)         : BOLTZ2 two-chain complex (co-folded) -> CAPRI score
                        vs the reference (no docking step)
  C (co-fold + refine): BOLTZ2 two-chain complex -> split into receptor /
                        ligand -> HADDOCK3 oracle docking -> caprieval

All three use the same multi-DB MSA cache (the 8-DB search) and the same
oracle ``ambig.tbl`` (A and C) / reference (all). A is RE-RUN here (not
reused from ``gate4_serial``) so it is built from the NEW multi-DB MSA,
making the comparison fair (gate4_serial's A was built from the old
single-DB MSA).

Run (pifbif env)::

    conda run --no-capture-output -n pifbif python scripts/cofold_compare.py

Outputs::

    exports/cofold_compare_<stamp>/manifest.json
    exports/cofold_compare_<stamp>/summary.md

The run is resumable: BOLTZ2 reuses existing models (``done.json`` markers),
so an interrupted run re-launched with a NEW stamp re-does everything, but
a re-launch that reuses the same workdir reuses finished stages.
"""

from __future__ import annotations

import json
import logging
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

# Make the project root importable regardless of the cwd the script runs from.
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pifbif import benchmark, msa_precompute  # noqa: E402
from pifbif.config import Config  # noqa: E402
from pifbif.http import HttpClient  # noqa: E402
from pifbif.models import ProteinRecord  # noqa: E402
from pifbif.plugins.base import PluginContext  # noqa: E402
from pifbif.plugins.benchmark_chain import BenchmarkChainPlugin  # noqa: E402
from pifbif.plugins.ppi_chain import PpiChainPlugin  # noqa: E402

SCRIPT_DIR = Path(__file__).resolve().parent
CAPRI_SCORE = SCRIPT_DIR / "capri_score.py"


def find_validation_records(config: Config) -> list[ProteinRecord]:
    """Load the ``effector_validation`` records from ``cache/records/``."""
    records_dir = config.cache_dir / "records"
    found: list[ProteinRecord] = []
    for rec_dir in sorted(records_dir.iterdir()):
        rec_file = rec_dir / "record.json"
        if not rec_file.is_file():
            continue
        rec = ProteinRecord.from_json(rec_file.read_text())
        bm = rec.flags.get("benchmark")
        if bm and bm.get("track") == "effector_validation":
            found.append(rec)
    return found


def capri_score_single(model: Path, reference: Path, out_dir: Path) -> dict:
    """Score one model vs the reference with HADDOCK3 CAPRI (haddock3 env).

    Runs ``scripts/capri_score.py`` in the ``haddock3`` conda env (where
    ``haddock.libs.libcapri`` is installed) and parses its JSON stdout.
    """
    cmd = ["conda", "run", "--no-capture-output", "-n", "haddock3",
           "python", str(CAPRI_SCORE), str(model), str(reference), str(out_dir)]
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    lines = [ln for ln in proc.stdout.strip().splitlines() if ln.strip()]
    last = lines[-1] if lines else ""
    try:
        return json.loads(last)
    except (json.JSONDecodeError, ValueError):
        return {"error": (f"capri_score failed (exit {proc.returncode}): "
                          f"{proc.stderr.strip()[-300:]}")}


def _fmt(v, nd: int = 3) -> str:
    if v is None:
        return "-"
    if isinstance(v, float):
        return f"{v:.{nd}f}"
    return str(v)


def _metrics(d: dict, opt: str):
    """Normalize the per-option metric dict to (dockq, irmsd, lrmsd, fnat, top10)."""
    if opt == "B":  # single co-folded model (capri_score.py output)
        return d.get("dockq"), d.get("irmsd"), d.get("lrmsd"), d.get("fnat"), None
    # A / C: _summarize_capri output (best across the top models)
    return (d.get("best_dockq"), d.get("best_irmsd"),
            d.get("best_lrmsd"), d.get("best_fnat"), d.get("top10_success"))


def _write_summary(manifest: dict, export_root: Path) -> None:
    lines = [
        "# A/B/C co-folding comparison — effector-host validation complexes",
        "",
        f"Generated: {manifest['created_at']}",
        f"Complexes: {manifest['n_complexes']}",
        "",
        "All three strategies use the same multi-DB MSA cache and the same",
        "crystal reference. A and C additionally use the same oracle",
        "``ambig.tbl`` interface restraints.",
        "",
        "- **A** (baseline): BOLTZ2 monomers → PPLM-Contact → HADDOCK3 oracle docking → caprieval",
        "- **B** (co-fold): BOLTZ2 two-chain complex → CAPRI score vs reference (no docking)",
        "- **C** (co-fold + refine): BOLTZ2 two-chain complex → split → HADDOCK3 oracle docking → caprieval",
        "",
        "| PDB | Strategy | DockQ | iRMSD | lRMSD | Fnat | top-10 success |",
        "|-----|----------|-------|-------|-------|------|-----------------|",
    ]
    for e in manifest["entries"]:
        for opt in ("A", "B", "C"):
            d = e.get(opt)
            if isinstance(d, dict) and "error" not in d:
                dockq, irmsd, lrmsd, fnat, top10 = _metrics(d, opt)
                t10 = "-" if top10 is None else ("yes" if top10 else "no")
                lines.append(
                    f"| {e['pdb']} | {opt} | {_fmt(dockq)} | {_fmt(irmsd)} "
                    f"| {_fmt(lrmsd)} | {_fmt(fnat)} | {t10} |")
            elif isinstance(d, dict) and "error" in d:
                lines.append(f"| {e['pdb']} | {opt} | ERROR | - | - | - | - |")
            else:
                lines.append(f"| {e['pdb']} | {opt} | - | - | - | - | - |")
    lines.append("")
    # Mean DockQ across the complexes that succeeded per strategy.
    lines.append("Mean DockQ (over complexes where the strategy succeeded):")
    for opt in ("A", "B", "C"):
        vals = [_metrics(e[opt], opt)[0] for e in manifest["entries"]
                if isinstance(e.get(opt), dict) and "error" not in e[opt]
                and _metrics(e[opt], opt)[0] is not None]
        mean = sum(vals) / len(vals) if vals else None
        lines.append(f"- **{opt}**: {_fmt(mean)}  (n={len(vals)})")
    lines.append("")
    # Total wall-clock time (the important experiment output).
    tw = manifest.get("total_wallclock_s")
    if tw is not None:
        lines.append("## Wall-clock time")
        lines.append("")
        lines.append(f"- **Total A/B/C run: {tw:.1f} s "
                     f"({tw / 3600.0:.2f} h)**")
        msa = manifest.get("msa_precompute_s")
        abc = manifest.get("abc_run_s")
        if msa is not None:
            lines.append(f"  - MSA precompute: {msa:.1f} s")
        if abc is not None:
            lines.append(f"  - A/B/C stages: {abc:.1f} s")
        per_opt = manifest.get("per_option_wallclock_s") or {}
        if per_opt:
            lines.append("  - Per-option stage sums (CPU/GPU, not wall-clock):")
            for opt in ("A", "B", "C"):
                if opt in per_opt:
                    lines.append(f"    - **{opt}**: {per_opt[opt]:.1f} s")
        lines.append("")
    (export_root / "summary.md").write_text("\n".join(lines))


def _print_table(manifest: dict) -> None:
    print()
    print(f"{'PDB':<6} {'Strat':<6} {'DockQ':>7} {'iRMSD':>7} "
          f"{'lRMSD':>7} {'Fnat':>7}  top10")
    print("-" * 52)
    for e in manifest["entries"]:
        for opt in ("A", "B", "C"):
            d = e.get(opt)
            if isinstance(d, dict) and "error" not in d:
                dockq, irmsd, lrmsd, fnat, top10 = _metrics(d, opt)
                t10 = "-" if top10 is None else ("yes" if top10 else "no")
                print(f"{e['pdb']:<6} {opt:<6} {_fmt(dockq):>7} "
                      f"{_fmt(irmsd):>7} {_fmt(lrmsd):>7} {_fmt(fnat):>7}  {t10}")
            elif isinstance(d, dict) and "error" in d:
                print(f"{e['pdb']:<6} {opt:<6} {'ERROR':>7}")
            else:
                print(f"{e['pdb']:<6} {opt:<6} {'-':>7}")
    print()


def main() -> int:
    logging.basicConfig(level=logging.INFO,
                        format="%(levelname)s %(name)s: %(message)s")
    log = logging.getLogger("cofold_compare")
    # Total wall-clock timer (the important experiment output): spans the whole
    # run including MSA precompute + all A/B/C stages.
    t_start = time.monotonic()
    config = Config.load()
    http = HttpClient(config)
    records = find_validation_records(config)
    if not records:
        log.error("no effector_validation records found "
                  "(run `pifbif benchmark-gather --validation` first)")
        return 1
    records.sort(key=lambda r: r.flags["benchmark"]["pdb"])
    log.info("cofold compare: %d validation complexes: %s",
             len(records),
             ", ".join(r.flags["benchmark"]["pdb"] for r in records))

    plugin = BenchmarkChainPlugin()
    settings = {**plugin.DEFAULTS,
                **config.user_plugin_settings("benchmark_chain")}
    ctx = PluginContext(config, http, record=records[0], records=records,
                        settings=settings, overrides={})

    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    work_root = config.cache_dir / "work" / f"cofold_compare_{stamp}"
    export_root = config.exports_dir / f"cofold_compare_{stamp}"
    logs_root = work_root / "logs"
    work_root.mkdir(parents=True, exist_ok=True)
    export_root.mkdir(parents=True, exist_ok=True)
    logs_root.mkdir(parents=True, exist_ok=True)

    # MSA precompute (idempotent; the 8-DB multi-DB MSAs are already cached).
    seqs: dict[str, str] = {}
    for rec in records:
        bm = rec.flags["benchmark"]
        for side in ("receptor", "ligand"):
            s = benchmark.extract_seq_from_pdb(Path(bm[side]))
            if s:
                seqs[f"{rec.record_id}:{side}"] = s
    db_prefixes = msa_precompute.msa_db_prefixes(settings)
    t_msa_start = time.monotonic()
    try:
        pre = msa_precompute.precompute(
            config.cache_dir, seqs, db_prefixes,
            msa_precompute.default_hhblits(),
            n_cpu=int(settings.get("precompute_n_cpu", 8)),
            parallel=int(settings.get("precompute_parallel", 4)),
            timeout=float(settings.get("precompute_timeout", 3600.0)),
            max_cores=int(settings.get("precompute_max_cores", 16)))
        n_new = sum(1 for v in pre.values() if v == "new")
        n_cached = sum(1 for v in pre.values() if v == "cached")
        n_err = sum(1 for v in pre.values() if v.startswith("error"))
        log.info("MSA precompute: %d new, %d cached, %d errors",
                 n_new, n_cached, n_err)
    except Exception as exc:  # noqa: BLE001 - cache is already filled
        log.warning("MSA precompute failed (continuing with existing cache): %s",
                    exc)
    t_msa_end = time.monotonic()

    manifest: dict = {
        "batch_id": f"cofold_compare_{stamp}",
        "pipeline": "cofold_compare",
        "created_at": datetime.now(UTC).isoformat(),
        "n_complexes": len(records),
        "settings": {k: settings[k] for k in (
            "ncores", "sampling", "nemsteps", "seed", "n_gpus", "gpu_ids",
            "boltz_gpu", "boltz_devices", "recycling_steps") if k in settings},
        "msa_dbs": db_prefixes,
        # Wall-clock timing (the important experiment output). Filled in at the
        # end of the run; None while in progress.
        "total_wallclock_s": None,
        "msa_precompute_s": None,
        "abc_run_s": None,
        "per_option_wallclock_s": {},
        "entries": [],
    }

    for rec in records:
        bm = rec.flags["benchmark"]
        pdb = bm["pdb"]
        receptor = Path(bm["receptor"])
        ligand = Path(bm["ligand"])
        reference = Path(bm["reference"])
        ambig = Path(bm["ambig"])
        seq_r = benchmark.extract_seq_from_pdb(receptor)
        seq_l = benchmark.extract_seq_from_pdb(ligand)
        entry_dir = work_root / pdb
        logs = logs_root / pdb
        logs.mkdir(parents=True, exist_ok=True)
        entry: dict = {
            "pdb": pdb,
            "effector": bm.get("effector"),
            "host": bm.get("host"),
            "status": "ok",
            "error": None,
            "A": None, "B": None, "C": None,
            "dimer": None,
            "durations": {},
        }
        log.info("=== %s (%s - %s) ===", pdb, bm.get("host"), bm.get("effector"))

        # ---- B: co-fold dimer (also feeds C) ----
        dimer_model: Path | None = None
        dimer_dir = entry_dir / "boltz_dimer"
        try:
            t0 = time.monotonic()
            dimer_model, msa_src, _ = plugin._boltz_dimer(
                ctx, seq_r, seq_l, dimer_dir, settings,
                f"dimer[{pdb}]", log_path=logs / "boltz_dimer.log")
            entry["durations"]["boltz_dimer"] = round(time.monotonic() - t0, 1)
            entry["dimer"] = {"model": str(dimer_model), "msa": msa_src}
            log.info("[%s] B co-fold dimer done (%.0f s, msa=%s)",
                     pdb, entry["durations"]["boltz_dimer"], msa_src)
        except Exception as exc:  # noqa: BLE001 - per-option isolation
            log.error("[%s] B co-fold dimer failed: %s", pdb, exc)
            entry["B"] = {"error": str(exc)}

        # B score (only if the dimer succeeded).
        if dimer_model is not None and not isinstance(entry.get("B"), dict):
            try:
                entry["B"] = capri_score_single(
                    dimer_model, reference, entry_dir / "capri_dimer")
                log.info("[%s] B co-fold CAPRI: %s", pdb, entry["B"])
            except Exception as exc:  # noqa: BLE001
                entry["B"] = {"error": f"capri score failed: {exc}"}

        # ---- A: monomers + contact + oracle docking ----
        try:
            t0 = time.monotonic()
            mon_r, msa_r, _ = plugin._boltz(
                ctx, seq_r, entry_dir / "boltz_monomer_r", settings,
                f"mono_r[{pdb}]", log_path=logs / "boltz_r.log")
            entry["durations"]["boltz_r"] = round(time.monotonic() - t0, 1)
            t0 = time.monotonic()
            mon_l, msa_l, _ = plugin._boltz(
                ctx, seq_l, entry_dir / "boltz_monomer_l", settings,
                f"mono_l[{pdb}]", log_path=logs / "boltz_l.log")
            entry["durations"]["boltz_l"] = round(time.monotonic() - t0, 1)
            entry["A_msa"] = {"receptor": msa_r, "ligand": msa_l}
            t0 = time.monotonic()
            contact_dir = entry_dir / "contact"
            contact_txt = plugin._contact(ctx, mon_r, mon_l, contact_dir,
                                          settings, log_path=logs / "contact.log")
            entry["durations"]["contact"] = round(time.monotonic() - t0, 1)
            entry["contact"] = str(contact_txt)
            t0 = time.monotonic()
            a_dir = entry_dir / "haddock3_oracle"
            plugin._haddock3(ctx, mon_r, mon_l, None, a_dir, settings,
                             reference=reference, restraints_tbl=ambig)
            plugin._copy_haddock3_log(a_dir, logs / "haddock3_oracle.log")
            entry["durations"]["haddock3_oracle"] = round(time.monotonic() - t0, 1)
            capri = plugin._read_capri(a_dir)
            if not capri:
                raise RuntimeError("no capri_ss.tsv under haddock3_oracle")
            entry["A"] = plugin._summarize_capri(capri)
            log.info("[%s] A baseline oracle: %s", pdb, entry["A"])
        except Exception as exc:  # noqa: BLE001 - per-option isolation
            log.error("[%s] A baseline failed: %s", pdb, exc)
            entry["A"] = {"error": str(exc)}

        # ---- C: co-fold dimer -> split -> oracle docking ----
        if dimer_model is not None:
            try:
                split_dir = entry_dir / "split"
                chain_r, chain_l = PpiChainPlugin._split_dimer(dimer_model,
                                                               split_dir)
                t0 = time.monotonic()
                c_dir = entry_dir / "haddock3_cofold_oracle"
                plugin._haddock3(ctx, chain_r, chain_l, None, c_dir, settings,
                                 reference=reference, restraints_tbl=ambig)
                plugin._copy_haddock3_log(c_dir, logs / "haddock3_cofold_oracle.log")
                entry["durations"]["haddock3_cofold_oracle"] = \
                    round(time.monotonic() - t0, 1)
                capri = plugin._read_capri(c_dir)
                if not capri:
                    raise RuntimeError("no capri_ss.tsv under haddock3_cofold_oracle")
                entry["C"] = plugin._summarize_capri(capri)
                log.info("[%s] C co-fold+refine oracle: %s", pdb, entry["C"])
            except Exception as exc:  # noqa: BLE001 - per-option isolation
                log.error("[%s] C co-fold+refine failed: %s", pdb, exc)
                entry["C"] = {"error": str(exc)}
        else:
            entry["C"] = {"error": "co-fold dimer failed (B prerequisite)"}

        manifest["entries"].append(entry)
        # Incremental manifest write (crash-safe: a killed run keeps results).
        (export_root / "manifest.json").write_text(json.dumps(manifest, indent=2))

    # ---- Total wall-clock time (the important experiment output) ----
    t_end = time.monotonic()
    manifest["total_wallclock_s"] = round(t_end - t_start, 1)
    manifest["msa_precompute_s"] = round(t_msa_end - t_msa_start, 1)
    manifest["abc_run_s"] = round(t_end - t_msa_end, 1)
    # Per-option wall-clock: sum of the per-stage durations that belong to each
    # strategy (A = monomers+contact+oracle; B = co-fold dimer; C = oracle on
    # the split dimer). These are CPU/GPU stage sums, not wall-clock, but they
    # show where each strategy's time goes.
    _OPT_STAGES = {
        "A": ("boltz_r", "boltz_l", "contact", "haddock3_oracle"),
        "B": ("boltz_dimer",),
        "C": ("haddock3_cofold_oracle",),
    }
    per_opt: dict[str, float] = {}
    for opt, stages in _OPT_STAGES.items():
        per_opt[opt] = round(
            sum(e["durations"].get(s, 0.0) for e in manifest["entries"]
                for s in stages), 1)
    manifest["per_option_wallclock_s"] = per_opt
    (export_root / "manifest.json").write_text(json.dumps(manifest, indent=2))
    log.info("TOTAL WALL-CLOCK: %.1f s (%.1f h) | MSA precompute %.1f s | "
             "A/B/C run %.1f s",
             manifest["total_wallclock_s"],
             manifest["total_wallclock_s"] / 3600.0,
             manifest["msa_precompute_s"], manifest["abc_run_s"])
    log.info("Per-option stage sums (s): %s", per_opt)

    _write_summary(manifest, export_root)
    log.info("cofold compare done: %s", export_root / "summary.md")
    _print_table(manifest)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
