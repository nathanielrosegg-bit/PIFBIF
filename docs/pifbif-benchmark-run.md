# PIFBIF Benchmark Run — How It Works

A plain-language guide to the PIFBIF benchmark pipeline: what a run does, where
inputs go, how outputs are handled, and how to recreate the run from scratch.
Focus is on the **settings files** (pipeline YAMLs, adapter config, wrapper
template, machine config) — not on databases or plugin internals.

---

## 1. What the run does

One command runs a *batch* of benchmark entries through a fixed chain of tools:

```
                +---------------------------------------------------------------+
                |  pifbif run pipeline_benchmark <batch_id>                     |
                +---------------------------------------------------------------+
                                     |
        BM5 entry (docking complex)   |   Effector entry (protein pair)
        -------------------------     |   -------------------------------
        1. BOLTZ2 predicts both       |   0. PPI scan over all effector
           monomers (from sequence),   |      pairs (one GPU job)
           scored vs ground-truth      |   1. BOLTZ2 predicts monomer A + B
           unbound PDBs (RMSD/TM)      |   2. PPLM-Contact on the two monomers
        2. PPLM-Contact on the         |   3. HADDOCK3 docking (restrained by
           experimental unbound        |      the predicted contacts)
           monomers
        3. HADDOCK3 x3 conditions:
           blind / restrained / oracle
           -> scored vs bound reference
              (DockQ, iRMSD, Fnat)
        4. Predicted contacts scored
           vs the true interface (F1)
```

Every stage runs as a subprocess in its own conda environment; the PIFBIF
`benchmark_chain` plugin is the in-process orchestrator that chains them,
logs each stage, isolates per-entry failures, and makes the run resumable.

---

## 2. Where everything lives

All paths are relative to the PIFBIF root (the directory containing
``pyproject.toml``, referred to below as ``<PIFBIF_ROOT>``):

| Path | What it is |
|---|---|
| `.pifbif.yaml` | **Per-machine settings** (conda env names for this node) |
| `pipelines/*.yaml` | **Pipeline definitions** (which plugins run, batch mode, settings) |
| `pifbif/plugins/<name>/plugin.yaml` | Plugin manifest (name, version, kind, conda env, install spec) |
| `pifbif/plugins/<name>/adapter.yaml` | **Adapter config** — how an external tool is invoked (binary, args, inputs, defaults, outputs) |
| `pifbif/plugins/<name>/templates/*.tmpl` | **Wrapper templates** — rendered into a script per run |
| `pifbif/plugins/<name>/installed.json` | Install marker (written by `pifbif plugins install`; presence = "installed") |
| `cache/benchmark/datasets/` | Downloaded datasets (BM5-clean, DFVF) |
| `cache/records/<record_id>/record.json` | One protein record (input unit of a run) |
| `cache/records/batches/<batch_id>.json` | **Batch manifest** — the list of records a run processes |
| `cache/work/batch_<batch_id>/benchmark/` | Per-run working files (entries, stage logs) — resumable state |
| `cache/failures/` | Quarantined output from failed external-tool calls |
| `exports/<batch_id>/benchmark/` | **User-facing results** (`manifest.json` + `summary.md`) |

Rule of thumb: **temporary state → `cache/`, user results → `exports/`**.

---

## 3. The settings files (the important part)

### 3.1 `.pifbif.yaml` — per-machine overrides

The only machine-specific settings file (gitignored). On this node it maps
plugin names to the *local* conda env names, which differ in casing:

```yaml
plugins:
  boltz2:
    conda_env: BOLTZ2
  pplm:
    conda_env: PPLM
  haddock3:
    conda_env: haddock3
```

Without this, PIFBIF would look for envs named `boltz2`/`pplm` and fail.

### 3.2 `pipelines/pipeline_benchmark.yaml` — the pipeline definition

A pipeline is just a named list of steps. The benchmark pipeline is a single
in-process step over a whole batch:

```yaml
name: pipeline_benchmark
description: PIFBIF benchmark — 25 BM5 complexes ... and 20 fungal effector pairs ...
batch: true            # <- operates on a batch of records, not one
steps:
  - plugin: benchmark_chain
```

`batch: true` means: load `cache/records/batches/<batch_id>.json`, load every
record it lists, and hand the whole list to the step.

The long comment block at the top of the file documents the stage flow and
the **settings precedence** (see 3.5).

### 3.3 `pifbif/plugins/haddock3/adapter.yaml` — how HADDOCK3 is invoked

PIFBIF never calls the HADDOCK3 CLI directly. The **adapter** turns a plugin
step into a concrete command line. Key parts of this file:

```yaml
binary: python
args:
  - "{workdir}/haddock3_wrapper.py"   # rendered wrapper script
  - "{input:receptor}"                # receptor PDB (absolute path)
  - "{input:ligand}"                  # ligand PDB
  - "{output_dir}"
  - "{input:restraints}"              # PPLM-Contact txt ("" = blind)
  - "{input:reference}"               # reference PDB ("" = no caprieval)
  - "{input:restraints_tbl}"          # pre-made AIR TBL ("" = unused)
inputs:
  - name: receptor
    type: pdb
  - name: ligand
    type: pdb
  - name: restraints
    type: value
    default: ""
  - name: reference
    type: value
    default: ""
  - name: restraints_tbl
    type: value
    default: ""
renders:
  - template: templates/haddock3_wrapper.py.tmpl
    dest: "{workdir}/haddock3_wrapper.py"
defaults:
  ncores: 4            # cores per HADDOCK3 module job
  sampling: 1000       # gdock: starting conformations
  nemsteps: 200        # emref + mdref: refinement steps
  kncs: 1.0            # NCS force constant
  top_clusters: 1000   # clusters considered
  top_models: 10       # models kept per cluster
  contact_prob_cutoff: 0.5   # keep PPLM-Contact contacts with prob >= this
  max_restraints: 20         # cap on TBL restraint entries
outputs:
  auto: true
  named:
    - name: ranked_structures
      glob: "{output_dir}/**/cluster_*_model_*.pdb"
```

Reading it top to bottom is reading the invocation:

1. `renders` — first the wrapper template is rendered into the workdir
   (setting placeholders filled in, see 3.4).
2. `binary` + `args` — then `python <wrapper> <receptor> <ligand> <output_dir>
   <restraints> <reference> <restraints_tbl>` is executed inside the
   `haddock3` conda env.
3. `defaults` — the scientific defaults baked into the rendered wrapper.
4. `outputs` — after the run, the adapter finds the ranked models with the
   glob and records them as the step's `ranked_structures` output.

### 3.4 `pifbif/plugins/haddock3/templates/haddock3_wrapper.py.tmpl` — the wrapper

The wrapper is a small Python script rendered per run (do not edit the
rendered copy; edit the template). It does four things:

1. **Fresh `run_dir`** — HADDOCK3 refuses a pre-existing non-empty
   `run_dir`, so any stale one under `<output_dir>` is deleted first.
2. **Chain relabel** — if receptor and ligand share chain IDs (common: both
   labelled `A`), the ligand's chains are relabelled to fresh letters so
   HADDOCK3 doesn't merge them into one chain.
3. **Restraints** — in priority order:
   - `restraints_tbl` (a pre-made HADDOCK AIR TBL, e.g. BM5 `ambig.tbl`) is
     used directly as `ambig_fname` (the *oracle* condition);
   - else the PPLM-Contact txt is converted to a TBL: top contacts with
     probability ≥ `contact_prob_cutoff`, capped at `max_restraints`
     (the *restrained* condition);
   - else no restraints (the *blind* condition).
4. **`workflow.cfg`** — a TOML-like HADDOCK3 workflow is written and
   `haddock3 workflow.cfg` is executed:

```
topoaa -> gdock -> emref -> mdref -> prodigyprotein -> clustfcc -> seletopclusts
                                                              (+ caprieval if a reference was given)
```

Settings appear in the template as `{{setting:...}}` placeholders that the
adapter replaces with resolved values at render time, e.g.:

```
ncores = {{setting:ncores}}
sampling = {{setting:sampling}}
nemsteps = {{setting:nemsteps}}
clean = false            # keep ranked models as plain .pdb (HADDOCK3's
                         # default clean=true gz-compresses them)
```

When a reference PDB was given, a `[caprieval]` block is appended (strings
must be quoted — HADDOCK3 parses the workflow with a TOML parser):

```
[caprieval]
reference_fname = "<reference.pdb>"
receptor_chain = "A"
ligand_chains = ["B"]
```

After HADDOCK3 exits, the wrapper self-verifies that
`cluster_*_model_*.pdb` models exist and prints `PASS`/`FAIL` (with a
diagnostic for the common "no complex formed" failure).

### 3.5 Settings precedence (highest wins)

| # | Where | Example |
|---|---|---|
| 1 | CLI `--set k=v` (repeatable) | `pifbif run pipeline_benchmark <batch> --set sampling=100` |
| 2 | Step `settings:` in the pipeline YAML | per-pipeline values |
| 3 | `.pifbif.yaml` → `plugins.<name>.<k>` | per-machine values |
| 4 | Adapter `defaults:` / plugin `DEFAULTS` | shipped scientific defaults |

The benchmark run uses reduced HADDOCK3 settings (defined in the
`benchmark_chain` plugin defaults, overridable as above):
`ncores=8, sampling=50, nemsteps=50, kncs=1.0, top_clusters=1000,
top_models=10, contact_prob_cutoff=0.05, max_restraints=20`, plus
`bm5_conditions=blind,restrained,oracle` and `effector_conditions=restrained`.

### 3.6 `plugin.yaml` manifests (briefly)

Each plugin directory has a `plugin.yaml` declaring `name`, `version`,
`kind` (`heavy` for the orchestrators), `module` (in-process plugins), and
`conda_env` (external plugins). External plugins also carry an `install:`
spec (git/conda/download) used by `pifbif plugins install`, which writes the
`installed.json` marker that PIFBIF checks before running the tool.

---

## 4. Where inputs go

| Input | From | To |
|---|---|---|
| BM5-clean dataset (230 complexes: unbound monomers, bound reference, `ambig.tbl`, `target.contacts5`) | git clone | `cache/benchmark/datasets/BM5-clean/HADDOCK-ready/` |
| DFVF effector lists (`plants.txt`, `Herb.txt`: UniProt ID + sequence) | curl | `cache/benchmark/datasets/DFVF/` |
| One benchmark entry | `pifbif benchmark-gather` | `cache/records/<entry_id>/record.json` — a standard protein record whose `flags["benchmark"]` dict carries the entry metadata (track, pdb id, absolute paths to receptor/ligand/reference/ambig/contacts5, or the pair's sequences) |
| The batch | `pifbif benchmark-gather` | `cache/records/batches/<batch_id>.json` — `{"batch_id": ..., "record_ids": [...]}` |
| Receptor + ligand PDBs | record metadata / upstream stages | wrapper argv → HADDOCK3 copies them into `run_dir/data/` |
| PPLM-Contact prediction txt | PPLM-Contact stage | wrapper argv (4th arg) → converted to a TBL |
| Reference PDB (BM5 only) | record metadata | wrapper argv (5th arg) → `[caprieval]` block |
| Oracle TBL (BM5 only) | BM5 `ambig.tbl` | wrapper argv (6th arg) → `ambig_fname` |
| Monomer sequences (BOLTZ2) | extracted from PDBs / record sequences | FASTA file in the stage workdir |

Per-entry working files (models, contacts, TBLs, `score.json`) are written
under `cache/work/batch_<batch_id>/benchmark/entries/<entry_id>/...`.

---

## 5. How outputs are handled

**Two audiences, two places:**

- **Working state** (`cache/work/...`) — everything a stage produces, kept so
  the run is resumable: a BOLTZ2 model, a contact txt, or a scored docking
  condition is *reused* if already present when the run is re-started.
- **User results** (`exports/<batch_id>/benchmark/`) — written at the end:
  - `manifest.json` — machine-readable per-entry results (status, docking
    metrics per condition, contact F1, monomer RMSD/TM-score, PPI scores);
  - `summary.md` — human-readable tables of the same.

**Per-step logs** (the "find every step later" guarantee):

```
cache/work/batch_<batch_id>/benchmark/logs/<entry_id>/<stage>.log
```

Each log contains the exact command, exit code, stdout and stderr of that
stage; HADDOCK3's own `run_dir/log` is copied in per condition.

**Inside a HADDOCK3 run** (`<output_dir>/haddock3_run/`):

```
haddock3_run/
├── log                       # HADDOCK3's own progress log
├── data/                     # staged receptor/ligand
├── 1_topoaa/ ... 6_seletopclusts/
│   └── cluster_<c>_model_<m>.pdb   # ranked models (plain .pdb, clean=false)
└── 7_caprieval/capri_ss.tsv        # per-model DockQ/iRMSD/lRMSD/Fnat (BM5 only)
```

**Failures:** a failed external-tool call is quarantined to
`cache/failures/<timestamp>-<context>/` and the *entry* is marked with an
error while the other entries continue (per-entry isolation). A failed
docking *condition* (e.g. blind docking finds no interface) does not stop the
other conditions.

**Install markers:** `pifbif/plugins/<name>/installed.json` — presence means
the tool is installed on this machine; `pifbif plugins install` writes it.

---

## 6. How to recreate the run (end-user recipe)

**Prerequisites** (already set up on this node):

- conda envs: `pifbif` (the CLI), `BOLTZ2`, `PPLM`, `haddock3`
- `.pifbif.yaml` at the PIFBIF root mapping plugin names → local env names
- plugins installed (`pifbif plugins list` shows them; markers present)

**Step 1 — gather the benchmark batch** (downloads datasets if missing,
selects entries, writes records + batch manifest):

```bash
conda run -n pifbif pifbif benchmark-gather \
    --n-bm5 25 --n-effector-pairs 20
# prints the new batch_id, e.g. benchmark4_20261011T132210Z
```

Options: `--n-bm5` (default 25), `--n-effector-pairs` (default 20),
`--min-len`/`--max-len` (effector length window, default 50–400 aa).

**Step 2 — run the pipeline** on that batch:

```bash
conda run -n pifbif pifbif run pipeline_benchmark <batch_id>
```

For a long unattended run, detach it and log it:

```bash
setsid bash -c 'PYTHONUNBUFFERED=1 conda run -n pifbif \
    pifbif run pipeline_benchmark <batch_id> > /tmp/benchmark_run.log 2>&1; \
    echo "EXIT_CODE=$?" >> /tmp/benchmark_run.log'
```

**Overriding settings** (no file edits needed):

```bash
pifbif run pipeline_benchmark <batch_id> \
    --set sampling=100 --set nemsteps=100 --set ncores=16 \
    --set bm5_conditions=blind,oracle
```

**Monitoring / results:**

- run log: `tail -f /tmp/benchmark_run.log`
- per-step logs: `cache/work/batch_<batch_id>/benchmark/logs/<entry>/<stage>.log`
- results: `exports/<batch_id>/benchmark/` → `summary.md`, `manifest.json`

**Resumability:** if the run dies (or you want to extend it), just re-run the
same `pifbif run pipeline_benchmark <batch_id>` command — completed stages
are detected and skipped.

---

## 7. Quick reference: file → role

| File | Role |
|---|---|
| `.pifbif.yaml` | machine-specific settings (conda env names) |
| `pipelines/pipeline_benchmark.yaml` | defines the benchmark run (batch, single step) |
| `pipelines/pipeline1.yaml` | defines the production PPI pipeline (same mechanism) |
| `pifbif/plugins/haddock3/adapter.yaml` | how HADDOCK3 is invoked + scientific defaults + output glob |
| `pifbif/plugins/haddock3/templates/haddock3_wrapper.py.tmpl` | rendered per run; builds `workflow.cfg`, handles restraints/caprieval, self-verifies |
| `pifbif/plugins/<name>/plugin.yaml` | plugin manifest (env, kind, install spec) |
| `cache/records/batches/<batch_id>.json` | which records the run processes |
| `cache/records/<id>/record.json` | one input record (`flags["benchmark"]` = entry metadata) |
| `cache/work/batch_<batch_id>/benchmark/` | resumable working state + per-stage logs |
| `exports/<batch_id>/benchmark/` | final user-facing results |
