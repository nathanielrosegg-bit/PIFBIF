# Plugin settings

How per-plugin settings are stored and resolved when running a plugin —
either as a step of a pipeline (`pifbif run <pipeline> <record>`) or as a
single plugin (`pifbif run <plugin> <record>`).

## The settings stack (highest precedence first)

| # | Layer | Where | Scope |
|---|-------|-------|-------|
| 1 | `--set key=value` | CLI option (repeatable) | one run |
| 2 | Pipeline step `settings:` | `pipelines/<name>.yaml` | one pipeline definition |
| 3 | User file | `PIFBIF_ROOT/.pifbif.yaml` | one machine / user |
| 4 | Adapter defaults | `pifbif/plugins/<name>/adapter.yaml` → `defaults:` | one plugin (version-controlled) |
| 5 | Tool defaults | whatever the external binary applies itself | the tool |

Explicit run-time intent wins; repo files are the version-controlled
baseline. A setting that is not in `adapter.yaml` `defaults:` and not
referenced by any `{setting:…}` / `{{setting:…}}` template is passed
through but produces a **warning** (it never fails a run).

## The user settings file

One file per machine: `PIFBIF_ROOT/.pifbif.yaml` (gitignored — it is
per-user state, not project state). Shape:

```yaml
plugins:
  boltz2:
    devices: cuda
    recycling_steps: 3
  haddock3:
    scoring: yes
```

Only `plugins.<name>` mappings and the reserved top-level `auto_create_envs`
key are read (see below); anything else in the file is ignored. An absent,
unreadable, or malformed file is treated as empty (the run proceeds on the
layers below it).

Load it programmatically via `Config`:

```python
cfg = Config.load()
cfg.user_settings                 # full parsed file ({} if absent)
cfg.user_plugin_settings("boltz2")  # -> {"devices": "cuda", "recycling_steps": 3}
```

## Reserved keys: `conda_env` and `auto_create_envs`

Two keys are PIFBIF settings, not tool settings — they are never passed
through to a plugin's argv:

| Key | Scope | Effect |
|-----|-------|--------|
| `plugins.<name>.conda_env` | per-plugin | Overrides the manifest's conda env name for this machine (e.g. `BOLTZ2` vs `boltz2`) |
| `auto_create_envs` | top-level, and per-plugin via `plugins.<name>.auto_create_envs` | Whether a missing plugin env may be auto-created at run time |

```yaml
auto_create_envs: false      # global opt-out
plugins:
  boltz2:
    conda_env: BOLTZ2        # machine-specific env name
    auto_create_envs: false  # ...except for the multi-GB BOLTZ2 stack
```

### Run-time env auto-create

When an external plugin's conda env is missing, `pifbif run` (single plugin
or pipeline step) can create it from the plugin's install spec before
running — **env-only**: declared `packages`/`channels` → `env_file` → a
minimal python env, plus any declared `pip` requirements. It never clones
sources, downloads archives, or writes the install marker; specs that need
source provisioning (git/download types, or a conda spec with a git `url`,
e.g. BOLTZ2) are refused with a pointer to `pifbif plugins install <name>`.

Resolution (highest precedence first):

1. `--auto-create-env` / `--no-auto-create-env` on `pifbif run` (per invocation);
2. `plugins.<name>.auto_create_envs` in `.pifbif.yaml`;
3. top-level `auto_create_envs` in `.pifbif.yaml`;
4. default: **on**.

Creation output is captured to `cache/logs/<plugin>-autoenv-<timestamp>.log`.
The GPU and disk preflight checks run *before* auto-create, so an env is
never provisioned on a machine that cannot run the tool. The bulk
`pifbif gather` path never auto-creates (heavy predictors are skipped and
recorded, as before); provision those explicitly with `pifbif plugins
install`.

## How each execution path consumes the stack

### Pipeline steps (external plugins)

`pifbif/pipelines.py` resolves each step's declared `settings:` values
(record refs / upstream refs / `$var` / literals) and passes them, plus
the user file's `plugins.<name>` mapping, to
`pifbif/adapter.py::run_step`, which merges:

```
overrides (--set)  >  step settings  >  user file  >  adapter.yaml defaults
```

The merged values are recorded in the step's `io.json` (`settings:`) so a
run is reproducible from its workdir alone.

### Pipeline steps (in-process plugins)

In-process steps receive the merged settings on their context:

```python
def run(self, record, ctx):
    workers = ctx.settings.get("workers", 1)
    ...
```

`ctx.settings` already has the precedence applied
(`--set` > step `settings:` > user file).

### Single-plugin runs

`pifbif run <plugin> <record>` passes the user file's `plugins.<name>`
mapping to the plugin's `PluginContext.settings` (in-process plugins).
For adapter-based plugins, `--set` overrides flow through the same
adapter stack (see Phase 3 of the pipeline-runner plan).

## Example

`pipelines/pipeline1.yaml`:

```yaml
steps:
  - plugin: boltz2
    settings: {recycling_steps: 3}
```

`PIFBIF_ROOT/.pifbif.yaml`:

```yaml
plugins:
  boltz2:
    devices: cuda
    recycling_steps: 5
```

`pifbif run pipeline1 P00533 --set devices=cpu`

| setting | --set | step | user | default | wins |
|---------|-------|------|------|---------|------|
| `devices` | `cpu` | – | `cuda` | `cpu` | `cpu` (layer 1) |
| `recycling_steps` | – | `3` | `5` | `20` | `3` (layer 2) |

## Gather source configuration

The `gather` sources (the curated six plus the fourteen key-free ones — see
`docs/databases.md`) are **in-process** plugins. They are *not* configured
through the `.pifbif.yaml` adapter stack above; that stack is for external
(subprocess) tools. Source knobs resolve as
**dataclass default → environment variable (`PIFBIF_*`) → explicit value**
(see `pifbif/config.py`).

**Which sources run** — `pifbif gather` honours two repeatable CLI flags:

```bash
pifbif gather P04637 --plugins uniprot --plugins alphafold   # only these
pifbif gather P04637 --exclude kegg --exclude hpa            # all but these
```

Every source defaults to `enabled` and runs unless excluded. Two are gated by
config/organism rather than a flag: `brenda` needs `PIFBIF_BRENDA_TOKEN`, and
`hpa` only runs for human records (taxon 9606). `taxonomy`, `kegg`, `uniprot`
and `uniparc` (the sequence-identity fallback used for NCBI/FASTA inputs) each
carry an `enabled` toggle on `Config.sources`.

**Per-source caps / endpoints** live on the `Config.sources.<name>` dataclass
(`base_url`, `max_entries`, `max_references`, `max_orthologs`, …) and can be
set programmatically:

```python
cfg = Config.load()
cfg.sources.oma.max_orthologs = 200
cfg.sources.openalex.mailto = "you@example.com"   # OpenAlex polite pool
```

**Relevant environment variables** (shared by all sources):

| Variable | Effect |
|---|---|
| `PIFBIF_ROOT` | project root (anchors `cache/` + `exports/`) |
| `PIFBIF_CACHE_DIR` / `PIFBIF_EXPORTS_DIR` | override cache / export locations |
| `PIFBIF_HTTP_TIMEOUT` / `PIFBIF_HTTP_RETRIES` / `PIFBIF_HTTP_MIN_INTERVAL` | per-request timeout, retry count, rate-limit floor (s) |
| `PIFBIF_NO_CACHE` | set to disable the 7-day raw-response cache |
| `PIFBIF_USER_AGENT` | User-Agent header (default `PIFBIF/0.1 (conda)`) |
| `PIFBIF_BRENDA_TOKEN` | BRENDA API token (enables the `brenda` source) |
| `PIFBIF_OPENALEX_MAILTO` | e-mail for OpenAlex's polite pool (higher rate limits) |

NCBI-backed calls (`clinvar`, `taxonomy`, the UniProt anchor's reference
/ CDS lookups, and the NCBI→UniProt resolver's sequence fetch) share one
`NcbiClient` throttled to NCBI's key-free
**3 requests/second** limit. A source that fails never aborts the gather: the
error is recorded in the record's provenance and the run continues (failure
isolation).
