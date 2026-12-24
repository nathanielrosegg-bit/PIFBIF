# Installing PIFBIF

PIFBIF is **conda-only** — no pip anywhere in the core install. Everything
runs on Linux; a GPU is optional (light gathering/analysis works on CPU;
structure-prediction plugins need one).

## 1. Requirements

- Linux (x86-64)
- [conda](https://docs.conda.io)/miniforge (Python 3.11+ via `environment.yml`)
- Optional: NVIDIA CUDA **or** AMD ROCm GPU for the heavy plugins
  (BOLTZ2, PPLM, HADDOCK3, DeepLoc, DeepTMHMM)
- Optional: ~220 GB UniRef30 database for the PPI-contact stage
  (see [DEPLOY.md](DEPLOY.md))

## 2. Core install

```bash
git clone https://github.com/nathanielrosegg-bit/PIFBIF.git
cd PIFBIF
conda env create -f environment.yml
conda activate pifbif
pifbif --help
```

The offline test suite needs no network and no GPU:

```bash
pytest tests/        # ~354 tests
```

## 3. Directory layout

| Path | Purpose | Tracked by git? |
|---|---|---|
| `pifbif/` | framework code + built-in plugins | yes |
| `pipelines/` | editable pipeline YAML definitions | yes |
| `cache/` | HTTP cache, records, MSA cache, downloads, failure quarantine | **no** (gitignored) |
| `exports/` | all user-facing outputs | **no** (gitignored) |
| `.pifbif.yaml` | per-machine settings (conda-env overrides, fleet workers) | **no** (gitignored) |

Temp files only ever land in `cache/`; user outputs only in `exports/`.

## 4. Plugins

List what is available and what is installed:

```bash
pifbif plugins list
pifbif plugins info <name>
```

Install a plugin with:

```bash
pifbif plugins install <name>
```

Installation is **best-effort and declarative**: each plugin's
`plugin.yaml` declares an `install:` block, and one of five provisioning
types runs:

| Type | What happens | Examples |
|---|---|---|
| `git` | clone into `plugins/<name>/source/`, create env, `pip install -e` | effectorp, targetp, esmfold |
| `conda` | `conda env create` from declared packages/env file | emboss, jackhmmer, boltz2 |
| `pip` | install a PyPI package into a fresh env | haddock3 |
| `download` | fetch an archive into `cache/downloads/<name>/`, extract, wire up | mmseqs2 |
| `manual` | create the env + shim; **you** provision the license-gated artifact into `source/` | signalp6, deeplloc2, deeptmhmm, chimerax, getarea |

Every step is recorded in `plugins/<name>/installed.json` (marker + notes —
the ground truth for what ran, including best-effort failures). Remove with
`pifbif plugins uninstall <name>` (`--purge` also deletes clones/downloads).

### License-gated tools (manual type)

Some orchestrated tools cannot be redistributed or auto-downloaded because
their licenses require you to accept terms (or because they are academic-use
only). For these, `pifbif plugins install <name>` creates the conda env and
records the manual steps; then:

1. Download the artifact from the official page listed in the plugin's
   `install.url` (see `pifbif plugins info <name>`).
2. Extract/place it into `pifbif/plugins/<name>/source/`.
3. Re-run `pifbif plugins install <name>` to wire up the shim.

Affected plugins: **signalp6**, **deeplloc2**, **deeptmhmm** (DTU Health
Tech), **chimerax** (UCSF), **getarea** (UTMB). See the third-party license
notice in the [README](README.md#plugins-and-third-party-licenses).

## 5. Per-machine configuration (`.pifbif.yaml`)

Machine-specific values live in `PIFBIF_ROOT/.pifbif.yaml` (never committed).
The reserved key `plugins.<name>.conda_env` overrides a manifest's conda env
name per machine — e.g. an ROCm box might name the BOLTZ2 env `boltz_rocm7`
while the manifest (the CUDA deployment target) says `boltz2`:

```yaml
plugins:
  boltz2:
    conda_env: boltz_rocm7
```

The same file controls **run-time env auto-create**: when an external
plugin's conda env is missing, `pifbif run` can create it from the install
spec — env-only (declared packages/`env_file`/minimal python + pip
requirements; no clones, downloads or install markers; git/download-type
specs defer to `pifbif plugins install`). It is on by default; disable it
globally or per-plugin with the reserved `auto_create_envs` key (or per
invocation with `--no-auto-create-env`). The bulk `pifbif gather` path never
provisions envs mid-run. Details: [docs/settings.md](docs/settings.md).

```yaml
auto_create_envs: false
plugins:
  boltz2:
    auto_create_envs: false   # opt out of the multi-GB BOLTZ2 stack
```

The same file declares the optional multi-server `fleet:` section — see
[docs/fleet-runbook.md](docs/fleet-runbook.md).

## 6. Environment variables

| Variable | Purpose |
|---|---|
| `PIFBIF_BRENDA_TOKEN` | free BRENDA API token (enables the BRENDA source; empty = skipped) |
| `PIFBIF_NO_CACHE` | set to bypass the HTTP cache for a run |
| `PIFBIF_LIVE_TESTS` | `1` enables live-API integration tests (off by default) |

## 7. Heavy structure chains

The BOLTZ2 → PPLM → HADDOCK3 chains and their benchmarks need extra
prerequisites (conda envs per tool, PPLM weights, optionally the staged
UniRef30 DB). See [DEPLOY.md](DEPLOY.md) for the full deployment checklist.
