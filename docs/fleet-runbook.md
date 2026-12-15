# PIFBIF fleet runbook

How to run a batch across multiple machines with the PIFBIF fleet
(`pifbif/fleet.py`). The fleet subdivides a batch's work — MSA searches and
per-pair stages (BOLTZ2, PPLM-Contact, HADDOCK3) — across a set of workers.

## Model

- **Control node** = the machine you invoke `pifbif run` on. It schedules work
  and reads results back; it does not have to be the most powerful machine.
  Nothing is hardcoded — whichever node runs the command is the control node.
- **Workers** = the machines that actually run items. Each worker is declared
  in the `fleet:` section of `PIFBIF_ROOT/.pifbif.yaml`.
- **Item** = one unit of work (one protein's MSA search, or one stage of one
  pair). Items are tracked in `<work_root>/fleet/items.json` with an atomic
  claim (a file lock) so two workers never run the same item; a crashed item
  is requeued and picked up again.
- The whole step runs **on the worker** (the worker writes the artifacts and
  the `io.json` result to the shared filesystem); the control node reads them
  back. This avoids stale directory listings on network filesystems.

## Per-worker prerequisites

Every worker needs:

| Prerequisite | Why | Check |
|---|---|---|
| The PIFBIF checkout (shared filesystem) | code + `sitecustomize.py` HADDOCK3 patches | same path on all nodes |
| conda envs `pifbif`, `PPLM`, `BOLTZ2`, `haddock3` | each stage runs in its env | `conda env list` |
| `conda` reachable on the worker's PATH | the adapter builds `conda run …` | the fleet auto-prepends the conda root derived from the worker python if it is missing |
| UniRef30 DB reachable (original Lustre path **or** a staged `db_cache`) | contact stage + MSA precompute read it | `pifbif db-stage` then `pifbif fleet-check` |
| GPU (for BOLTZ2 items) | BOLTZ2 items request `gpus=1`; a worker with `gpus=0` never gets them | `nvidia-smi` |
| SSH key from the control node (passwordless) | remote dispatch is `ssh -o BatchMode=yes <worker>` | `ssh <worker> hostname` |
| Sufficient free cores | HADDOCK3 items request `ncores` cores each | `source /etc/profile.d/Z00-gstat.sh` |

### Staging the DB (optional, speeds up the contact stage)

```bash
# on the worker (or via the control node targeting it)
conda run -n pifbif pifbif db-stage
```

This copies the 220 GB UniRef30 DB (all 6 files) to the worker's `db_cache`
(default `/dev/shm/uniref30`) with per-file size verification and a marker.
Set the worker's `db_cache` in the `fleet:` section to the staged path; use
`db_cache: null` to read from the original Lustre location instead.

> Do **not** stage on a `/dev/shm` that is actively cleaned (some nodes wipe
> it within minutes); verify persistence before relying on it.

## Configuring the fleet (`.pifbif.yaml`)

```yaml
fleet:
  msa_cache_dir: cache/msa        # shared MSA cache (relative to PIFBIF root)
  workers:
    - name: woese
      ssh: null                    # null => this node is the worker when invoked here
      cores: 128
      gpus: 2
      max_jobs: 8
      db_cache: /dev/shm/uniref30/UniRef30_2023_02
    - name: handelsman
      ssh: handelsman             # ssh alias / hostname
      cores: 128
      gpus: 0
      max_jobs: 8
      db_cache: null              # read the DB from its original Lustre location
```

Locality is hostname-based: a worker is "local" when `ssh: null` **or**
`ssh == <this node's hostname>`, so the single shared `.pifbif.yaml` works no
matter which node is the control node. Add or remove workers by editing this
section — no code change.

## Preflight

```bash
conda run -n pifbif pifbif fleet-check
```

For each worker it verifies: reachable (local in-process, or remote via
`worker-exec --check` over SSH), required conda envs present, own `db_cache`
staged (when set), and reports cores/GPUs/load. It exits non-zero if any
worker is not ready — run it before a long distributed run.

## Running a batch with the fleet

```bash
conda run -n pifbif pifbif run pipeline_benchmark <batch_id> --set use_fleet=true
```

`use_fleet` defaults to `false` (serial on the control node). With it `true`:
- the MSA precompute pass runs as fleet `msa` items (one HHblits search per
  unique sequence);
- each pair's stages are dispatched as `stage` items with dependencies
  (BOLTZ2 monomers → contact → HADDOCK3 conditions);
- the scheduler spreads items by free cores/GPUs (GPU headroom is weighted
  heavily, so BOLTZ2 goes to GPU workers and HADDOCK3/contact fill the CPU
  workers);
- results are read back from each item's `io.json` and finalized on the
  control node.

Item state lives in `<work_root>/fleet/items.json` (plus `state.lock` and
`payloads/`). A run is resumable: already-`done` items are seeded and skipped
on re-run.

## Troubleshooting

| Symptom | Cause / fix |
|---|---|
| `No such file or directory: 'conda'` on a worker | `conda` not on that worker's PATH. The fleet auto-prepends the conda root derived from the worker python; if it still fails, add conda's `bin/` to the worker's PATH. |
| `unknown setting 'use_fleet'` warning on a worker | benchmark-level `--set` keys leaking into a worker plugin's overrides. Fixed by filtering settings to the adapter's declared settings; if you see it, you're on an older build. |
| An item never schedules | it requests a resource the worker lacks (e.g. a BOLTZ2 item on a `gpus: 0` worker) — add a GPU worker or lower the request. |
| A stuck item | `requeue_stale` recovers items claimed too long ago; live in-flight items (HADDOCK3 runs for hours) are never requeued. |
| A worker unreachable | check the SSH key (`ssh <worker> hostname`) and that the `ssh:` value matches the worker's hostname/alias. |
