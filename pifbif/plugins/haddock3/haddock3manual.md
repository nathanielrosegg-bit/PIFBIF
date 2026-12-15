# HADDOCK3 Manual

HADDOCK3 is the next-generation integrative modelling software of the long-lasting
HADDOCK docking tool. It is a complete rethinking and rewrite of the HADDOCK2.x
series: instead of a rigid three-step pipeline (rigid-body docking *it0*,
semi-flexible refinement *it1*, final refinement *itw*), HADDOCK3 lets you build
**custom workflows** by combining independent simulation modules — "a puzzle of
many pieces" that you can chain freely, including duplicating a step.

> Source: [HADDOCK3 User Manual](https://www.bonvinlab.org/haddock3-user-manual/haddock3.html),
> [Command line interfaces](https://www.bonvinlab.org/haddock3-user-manual/clis.html),
> [Workflow configuration file](https://www.bonvinlab.org/haddock3-user-manual/config_file.html).
> This box runs HADDOCK3 **2026.8.0** in the conda env `haddock3`.

## What it does

HADDOCK3 performs integrative (restraint-driven) molecular docking. You supply one or
more PDB molecules plus optional interaction restraints, and it runs a sequence of
modules that sample, refine, score, and cluster the resulting complexes. The final
output is a ranked set of docking models.

Not (yet) ported from HADDOCK2.x: NMR RDC/PCS/diffusion-anisotropy restraints,
cryo-EM restraints, and coarse-graining. Anything expressible as **ambiguous
interaction restraints** is supported, as are the ab initio docking modes.

## Module categories

Modules are catalogued into five categories (no constraint on piping across categories):

| Category    | Modules (installed 2026.8.0) |
|-------------|-------------------------------|
| topology    | `topoaa`, `topocg` |
| sampling    | `gdock`, `lightdock`, `rigidbody` |
| refinement  | `cgtoaa`, `emref`, `flexref`, `mdref`, `openmm` |
| scoring     | `deeprank`, `emscoring`, `mdscoring`, `prodigyligand`, `prodigyprotein`, `sasascore` |
| analysis    | `alascan`, `caprieval`, `caprifilter`, `clustfcc`, `clustrmsd`, `contactmap`, `filter`, `ilrmsdmatrix`, `rmsdmatrix`, `rnascan`, `seletop`, `seletopclusts` |

A workflow **must start with a topology module** (`topoaa` for atomistic runs).

## The standard workflow

The classic protein–protein protocol (the one PIFBIF's adapter drives):

```
topoaa -> gdock -> emref -> mdref -> prodigyprotein -> seletopclusts
```

- `topoaa` — build atomistic topologies (preprocesses the input PDBs by default).
- `gdock` — genetic (evolutionary) sampling of initial complexes.
- `emref` — energy-minimisation refinement (CNS).
- `mdref` — molecular-dynamics refinement (CNS).
- `prodigyprotein` — score complexes with the ProDiGy protein–protein potential.
- `seletopclusts` — cluster the scored models and select the top-ranked ones.

## Command line interface

HADDOCK3 has no GUI; everything is driven from the command line. The main CLI:

```bash
haddock3 <workflow.cfg>
```

Optional flags:

- `--restart <module_id>` — restart from a step; folders from that step onward are deleted.
- `--extend-run <run_directory>` — continue from a run prepared with `haddock3-copy`.
- `--setup` — only set up the run (validate config, create folders), do not execute.
- `--log-level {DEBUG,INFO,WARNING,ERROR,CRITICAL}`, `-v` (version).

### Other CLIs

| CLI | Purpose |
|-----|---------|
| `haddock3-cfg` | List module parameters / defaults (`haddock3-cfg -m <module>`). |
| `haddock3-pp` | Pre-process input PDBs (`haddock3-pp a.pdb b.pdb [-odir DIR] [-s SUFFIX] [-d]`). |
| `haddock3-restraints` | Generate ambiguous / unambiguous restraints (sub-commands). |
| `haddock-restraints` | Standalone restraint generator (own docs). |
| `haddock3-score` | Score a single complex (`haddock3-score complex.pdb [-p w_vdw 0.5 ...]`). |
| `haddock3-analyse` | Analyse run steps / CAPRI metrics (`haddock3-analyse -r run -m 2 5 6`). |
| `haddock3-traceback` | Connect models across all workflow steps (`haddock3-traceback run`). |
| `haddock3-re` | Recompute `caprieval` / `clustfcc` / `clustrmsd` with new parameters. |
| `haddock3-copy` | Copy a run (and selected modules) to a new run dir. |
| `haddock3-clean` | Archive/compress a run (`.pdb`/`.psf` -> `.gz`, `.seed`/`.con` -> `.tgz`). |
| `haddock3-unpack` | Reverse of `haddock3-clean`. |

## Workflow configuration file

Workflows are defined in plain text files **similar to TOML** (not YAML): global
`key = value` parameters, then one `[module]` section per module in execution order.

Two **mandatory** global parameters:

- `run_dir` — the folder to create for the run. It must **not** already exist as a
  non-empty directory, and may only contain `[a-zA-Z0-9._-/]` characters.
- `molecules` — a list of **1–20 PDB files** (single molecules or ensembles with
  `MODEL`/`ENDMDL`). These are the docking inputs.

Common optional global parameters: `mode` (`local`), `ncores`, `postprocess`
(default `true` — runs `haddock3-analyse` + `haddock3-traceback` at the end),
`clean` (default `true` — archives the run), `preprocess`.

### Minimal valid workflow (verified against installed 2026.8.0)

```toml
run_dir = "my-run"
molecules = ["receptor.pdb", "ligand.pdb"]
mode = "local"
ncores = 4

[topoaa]
ncores = 4

[gdock]
ncores = 4
sampling = 1000

[emref]
ncores = 4
nemsteps = 20000
kncs = 10

[mdref]
ncores = 4
nemsteps = 20000
kncs = 10

[prodigyprotein]
ncores = 4

[seletopclusts]
ncores = 4
top_clusters = 10
```

> **Version note:** the installed 2026.8.0 uses `nemsteps` / `kncs` for `emref`/`mdref`
> and `sampling` for `gdock`. Some online examples show `nsteps` and a
> `score_function` key; those are **not** accepted by this version — use the keys
> above (confirm any module's parameters with `haddock3-cfg -m <module>`).

## Restraints

Restraints are supplied **per module** (not globally). The common keys:

- `ambig_fname` — ambiguous interaction restraints file.
- `unambig_fname` — unambiguous (strict) restraints file.
- `hbond_fname` — hydrogen-bond restraints file.

Generate them with `haddock3-restraints` (or the standalone `haddock-restraints`).
Without restraints, HADDOCK3 runs an ab initio (restraint-free) docking.

## Inputs and outputs

- **Input:** PDB files (fetched by PIFBIF from RCSB when given as a bare 4-char PDB id).
- **Run layout:** `run_dir/data/<step>_<module>/...`, `run_dir/log/`,
  `run_dir/data/configurations/`.
- **Final ranked models:** written by `seletopclusts` as
  `cluster_<clt_rank>_model_<clt_model_rank>.pdb` inside the `seletopclusts` module
  folder (e.g. `run_dir/5_seletopclusts/cluster_1_model_1.pdb`).
  **There is no `ranked_structures/` folder** — that path does not exist in HADDOCK3.
- **Analysis:** with `postprocess = true`, an `analysis/` folder with `report.html`
  (CAPRI metrics, score-vs-RMSD plots) is produced per analysed step.

## PIFBIF adapter

PIFBIF drives HADDOCK3 through a small wrapper (see `adapter.yaml`):

1. Materialises the `receptor` and `ligand` PDB inputs into the workdir.
2. Renders a wrapper script that creates a **fresh** `run_dir` under the output dir,
   writes the TOML workflow above, and runs `haddock3 <workflow.cfg>`.
3. Captures the named output `ranked_structures` = the top
   `cluster_*_model_*.pdb` file.

So a PIFBIF step looks like:

```yaml
- plugin: haddock3
  inputs:
    receptor: boltz2.outputs.predicted_structure   # a .pdb from an upstream step
    ligand: record.accessions.pdb[0]               # a PDB id (fetched from RCSB)
```

## Self-check

- `haddock3 --version` prints the version.
- `haddock3-cfg -m seletopclusts` lists that module's parameters.
- `haddock3 --setup <workflow.cfg>` validates a workflow without running it
  (creates `run_dir/data/0_topoaa` + `configurations`).
- A full run ends with `seletopclusts` producing `cluster_*_model_*.pdb` files and
  (with `postprocess`) an `analysis/` report.
