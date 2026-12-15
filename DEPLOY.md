# PIFBIF — Deployment Checklist

How to move PIFBIF to a new machine (or a new cluster) and run its batch
pipelines **hands-off**.

Three batch orchestrators share the same prerequisites and the same two
command shapes:

| Pipeline | Orchestrator | What it does |
|---|---|---|
| `pipeline1` | `ppi_chain` | PPI scan → BOLTZ2 monomers + dimer → PPLM-Contact → HADDOCK3 (monomers + dimer) |
| `pipeline_benchmark` | `benchmark_chain` | BM5 + same-organism effector-pair benchmark (blind/restrained/oracle docking, best-of-N seeds) + known-complex validation track |
| `Effector_scanner1` | `effector_scanner` | effector–genome PPI scan + restrained docking |

You only ever run two commands (substitute the pipeline + batch id):

```bash
conda run -n pifbif pifbif gather <organism> --limit 50 --plugins uniprot   # make the batch
conda run -n pifbif pifbif run <pipeline> <batch_id>                        # run the whole chain
```

There are no interactive steps (BOLTZ2 runs offline; PPLM-Contact and HADDOCK3
are non-interactive). A run only *succeeds* if the prerequisites below are
present on the machine.

> Paths below use `<home>` = the user's home on the **current** node
> (`/lustre/BIF/nobackup/roseg001`). On the new machine, substitute its home.

## 1. Prerequisites

| Prerequisite | Current location | Size | Travels with the PIFBIF dir? |
|---|---|---|---|
| conda env `pifbif` | `<home>/miniforge3/envs/pifbif` | small | **NO** |
| conda env `PPLM` | `<home>/miniforge3/envs/PPLM` | large (torch) | **NO** |
| conda env `BOLTZ2` | `<home>/miniforge3/envs/BOLTZ2` | large (torch) | **NO** |
| conda env `haddock3` | `<home>/miniforge3/envs/haddock3` | medium | **NO** |
| PPLM weights | `pifbif/plugins/pplm/source/PPLM/weights/` | ~1 GB | **YES** |
| BOLTZ2 weights | boltz model cache (auto-downloaded on first run) | ~1 GB | auto (needs internet) |
| UniRef30 ffindex DB | `<home>/databases/uniclust30/` | **220 GB** | **NO** |
| HH-suite (`hhblits`, `reformat.pl`, …) | `<home>/programs/hh-suite/` | 271 MB | **NO** |
| ESM-MSA model | `<home>/programs/PPLM/models/esm_msa1_t12_100M_UR50S.pt` | 1.3 GB | **NO** |
| CUDA GPU | — | — | — |

Notes:
- The UniRef30 DB is **~280 GB across 6 files** (`UniRef30_2023_02_{a3m,cs219,hhm}.{ffdata,ffindex}`).
  All 6 are needed: `hhblits -n 3` (the contact-stage flags) also reads the
  precomputed consensus `<prefix>_cs219.ffdata`.
- The DB is only read by the **contact stage** (and the MSA precompute pass);
  the PPI scan does not use it. The per-protein MSA cache (`cache/msa/`) makes
  DB reads a one-time cost per unique protein.

## 2. What to copy to the new machine

1. **The PIFBIF dir** (code + PPLM repo + PPLM weights + boltz repo).
2. **The 4 conda envs**: `<home>/miniforge3/envs/{pifbif,PPLM,BOLTZ2,haddock3}`
   (copy them, or recreate with `conda` — copying is faster but large).
3. **UniRef30** (220 GB): the 6 ffindex files in `<home>/databases/uniclust30/`.
4. **HH-suite**: `<home>/programs/hh-suite/` (need `build/src/{hhblits,hhmake,hhfilter}`
   and `scripts/reformat.pl`).
5. **ESM-MSA model**: `<home>/programs/PPLM/models/esm_msa1_t12_100M_UR50S.pt`.

## 3. What to edit on the new machine (one file: `.pifbif.yaml`)

All machine-specific values live in `PIFBIF_ROOT/.pifbif.yaml`. There is no
hardcoded path to edit in the source anymore (the PPLM contact config reads
environment variables with Lustre fallbacks).

### a. conda-env name overrides
The manifests use lowercase names (`boltz2`, `pplm`, `haddock3`). If the new
machine's envs are named differently (e.g. uppercase `BOLTZ2`/`PPLM`), set:

```yaml
plugins:
  boltz2:
    conda_env: BOLTZ2
  pplm:
    conda_env: PPLM
  haddock3:
    conda_env: haddock3
```

If the envs are named exactly `boltz2`/`pplm`/`haddock3`, leave this empty.

### b. UniRef30 location (per worker)
The contact stage and MSA precompute read the DB from the `uniref30` setting
(injected as the `PIFBIF_UNIREF30` env var). It is the ffindex **prefix** —
the 6 `.ffdata`/`.ffindex` files must sit in that directory (flat layout).
Default is the Lustre location; for a fast local copy, stage it first:

```bash
conda run -n pifbif pifbif db-stage            # copy the 220 GB DB to the worker's db_cache
```

Then point the worker at it in the `fleet:` section (see §5) or set
`uniref30` in `.pifbif.yaml`. `db_cache: null` falls back to reading the DB
from its original Lustre location.

## 4. The run command (match your GPU count)

The orchestrators **default to 2 GPUs** (`n_gpus=2`, `gpu_ids=0,1`).

- **2 GPUs** — run as-is:
  ```bash
  conda run -n pifbif pifbif run <pipeline> <batch_id>
  ```
- **1 GPU** — override the fan-out:
  ```bash
  conda run -n pifbif pifbif run <pipeline> <batch_id> --set n_gpus=1 --set gpu_ids=0
  ```

Pipeline-specific knobs (all via `--set`):
- `pipeline1`: production PPI threshold is **0.8**; for a smoke test lower it
  (`--set ppi_threshold=0.15`) and reduce HADDOCK3 cost
  (`--set sampling=200 --set nemsteps=50 --set ncores=2`).
- `pipeline_benchmark`: `bm5_conditions` (default `blind,restrained,oracle`),
  `seeds` (best-of-N HADDOCK3 seeds, default 1), `use_fleet` (default `false`).
- `Effector_scanner1`: `effector_conditions` (default `restrained`).

## 5. Multi-server fleet (optional)

To spread a batch across machines (e.g. a GPU control node + a CPU worker),
configure the `fleet:` section of `.pifbif.yaml` and run with
`--set use_fleet=true`. The control node is whichever machine invokes
`pifbif run`; workers are added/removed in the config. See
[`docs/fleet-runbook.md`](docs/fleet-runbook.md) for per-worker prerequisites
(envs, `db-stage`, SSH keys, load check) and the `pifbif fleet-check`
preflight.

## 6. Verify on the new machine (before the full run)

```bash
conda run -n pifbif pifbif plugins list                                   # all plugins discoverable
conda run -n PPLM  python -c "import torch; print(torch.cuda.is_available())"  # GPU visible
conda run -n BOLTZ2 boltz --help                                         # boltz importable
conda run -n pifbif pifbif fleet-check                                   # (only if using the fleet)
```

Then a small end-to-end (4 proteins, reduced HADDOCK3):
```bash
conda run -n pifbif pifbif gather 562 --limit 4 --plugins uniprot
conda run -n pifbif pifbif run pipeline1 <batch_id> \
    --set ppi_threshold=0.15 --set sampling=200 --set nemsteps=50 --set ncores=2
```
Check `exports/<batch_id>/<pipeline>/` for the per-pair artifacts (monomer/dimer
PDBs, contact txt, TBL restraints, top-3 HADDOCK3 models, `manifest.json`,
`summary.md`).

## 7. Finding the batch id

- `pifbif gather` **prints it**:
  `batch <batch_id> (N records) — run batch pipelines with: pifbif run <pipeline> <batch_id>`
- Or list the batch manifests: `ls <PIFBIF>/cache/records/batches/`
  (each `<batch_id>.json` is a batch; the filename is the id).
