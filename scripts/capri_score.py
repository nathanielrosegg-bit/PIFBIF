#!/usr/bin/env python
"""Score ONE model PDB against a reference PDB with HADDOCK3 CAPRI metrics.

This is a small standalone helper for the A/B/C co-folding comparison
(option B: a BOLTZ2 co-folded complex scored directly against the crystal
reference, with no HADDOCK3 docking step). It reuses HADDOCK3's own CAPRI
implementation (``haddock.libs.libcapri.CAPRI``) so the metrics are
identical to the ``caprieval`` module the pipeline uses for options A and C.

It must run in the ``haddock3`` conda env (``libcapri`` is installed there,
not in the pifbif env)::

    conda run --no-capture-output -n haddock3 python capri_score.py \
        <model.pdb> <reference.pdb> <out_dir> [receptor_chain] [ligand_chains]

Prints a single JSON object with the CAPRI metrics to stdout, e.g.::

    {"dockq": 0.57, "irmsd": 4.1, "lrmsd": 6.2, "ilrmsd": 5.0,
     "fnat": 0.8, "rmsd": 7.3}

On failure (e.g. the sequence alignment between model and reference fails)
it prints ``{"error": "..."}`` and exits non-zero.
"""

import json
import sys
from pathlib import Path

from haddock.libs.libcapri import CAPRI


def main() -> int:
    if len(sys.argv) < 4:
        print(json.dumps({"error": "usage: capri_score.py <model> <reference> "
                                   "<out_dir> [receptor_chain] [ligand_chains]"}))
        return 2
    model = Path(sys.argv[1])
    reference = Path(sys.argv[2])
    out_dir = Path(sys.argv[3])
    receptor_chain = sys.argv[4] if len(sys.argv) > 4 else "A"
    ligand_chains = (sys.argv[5].split(",") if len(sys.argv) > 5 else ["B"])
    for p in (model, reference):
        if not p.is_file():
            print(json.dumps({"error": f"missing PDB: {p}"}))
            return 1
    out_dir.mkdir(parents=True, exist_ok=True)

    # Same parameter values as the caprieval module defaults (defaults.yaml):
    # backbone atoms, sequence alignment, irmsd_cutoff 10 A, fnat_cutoff 5 A.
    params = {
        "allatoms": False,
        "receptor_chain": receptor_chain,
        "ligand_chains": ligand_chains,
        "keep_hetatm": False,
        "alignment_method": "sequence",
        "lovoalign_exec": "",
        "fnat": True,
        "fnat_cutoff": 5.0,
        "irmsd": True,
        "irmsd_cutoff": 10.0,
        "lrmsd": True,
        "ilrmsd": True,
        "dockq": True,
        "global_rmsd": True,
    }
    try:
        capri = CAPRI(1, model, out_dir, reference, params)
        result = capri.run()
    except Exception as exc:  # noqa: BLE001 - report any scoring failure as JSON
        print(json.dumps({"error": f"capri scoring failed: {exc}"}))
        return 1
    if result is None:
        print(json.dumps({"error": "alignment failed between model and reference"}))
        return 1
    out = {
        "dockq": result.dockq,
        "irmsd": result.irmsd,
        "lrmsd": result.lrmsd,
        "ilrmsd": result.ilrmsd,
        "fnat": result.fnat,
        "rmsd": result.rmsd,
    }
    print(json.dumps(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
