#!/usr/bin/env python3
"""PPLM_PPI scan over the 19 validation pairs (host x effector).

Runs ``run_pplm-ppi.py`` (PPLM plugin) for each pair and records the
predicted interaction probability (0-1, sigmoid output) plus wall-clock
time per pair. Designed to run on a CPU-only worker; the PPLM_PPI script
falls back to CPU when no GPU is available.

Inputs:  <workdir>/<pdb>_host.fasta, <workdir>/<pdb>_effector.fasta
Output:  <workdir>/ppi_results.json (incremental, resumable) + stdout log

Usage:
    python scripts/ppi_scan.py <workdir> [pdb ...]

With no pdb args, scans every pair found in the workdir.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

# PPLM checkout inside this PIFBIF tree (plugins/pplm/source/PPLM); override
# with $PIFBIF_PPLM_SCRIPT for an out-of-tree clone.
PPLM_SCRIPT = os.environ.get(
    "PIFBIF_PPLM_SCRIPT",
    str(Path(__file__).resolve().parents[1]
        / "pifbif" / "plugins" / "pplm" / "source" / "PPLM" / "run_pplm-ppi.py"),
)
# Interpreter of the PPLM conda env (e.g. the env's bin/python).
PPLM_PYTHON = os.environ.get("PIFBIF_PPLM_PYTHON", "python")
PER_PAIR_TIMEOUT_S = 7200.0


def parse_score(stdout: str) -> float | None:
    """Extract the PPI probability from 'Predicted interaction score: [x]'."""
    for line in stdout.splitlines():
        if "Predicted interaction score" in line:
            val = line.split(":", 1)[1].strip().strip("[]")
            try:
                return float(val)
            except ValueError:
                return None
    return None


def scan_pair(pdb: str, workdir: str) -> dict:
    host = os.path.join(workdir, f"{pdb}_host.fasta")
    eff = os.path.join(workdir, f"{pdb}_effector.fasta")
    t0 = time.time()
    try:
        proc = subprocess.run(
            [PPLM_PYTHON, PPLM_SCRIPT, host, eff],
            capture_output=True, text=True, timeout=PER_PAIR_TIMEOUT_S,
        )
        rc, out, err = proc.returncode, proc.stdout, proc.stderr
        timed_out = False
    except subprocess.TimeoutExpired:
        rc, out, err, timed_out = 124, "", "timeout", True
    dt = time.time() - t0
    score = None if timed_out else parse_score(out)
    entry = {
        "pdb": pdb,
        "score": score,
        "seconds": round(dt, 1),
        "rc": rc,
        "timed_out": timed_out,
    }
    if rc != 0 or score is None:
        entry["stderr_tail"] = err[-800:]
    return entry


def main() -> int:
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    workdir = sys.argv[1]
    results_path = os.path.join(workdir, "ppi_results.json")
    results: dict = {}
    if os.path.exists(results_path):
        results = json.load(open(results_path))

    if len(sys.argv) > 2:
        pdbs = sys.argv[2:]
    else:
        pdbs = sorted(
            f[: -len("_host.fasta")]
            for f in os.listdir(workdir)
            if f.endswith("_host.fasta")
        )

    for pdb in pdbs:
        if pdb in results and results[pdb].get("score") is not None:
            print(f"[skip] {pdb}: already scored {results[pdb]['score']:.4f}", flush=True)
            continue
        print(f"[start] {pdb}", flush=True)
        entry = scan_pair(pdb, workdir)
        results[pdb] = entry
        json.dump(results, open(results_path, "w"), indent=1)
        if entry["score"] is not None:
            print(f"[done] {pdb}: PPI probability = {entry['score']:.4f} "
                  f"({entry['seconds']:.0f}s)", flush=True)
        else:
            print(f"[FAIL] {pdb}: rc={entry['rc']} timed_out={entry['timed_out']} "
                  f"stderr={entry.get('stderr_tail', '')[-300:]}", flush=True)

    print("ALL DONE", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
