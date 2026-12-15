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

Only `plugins.<name>` mappings are read; anything else in the file is
ignored. An absent, unreadable, or malformed file is treated as empty
(the run proceeds on the layers below it).

Load it programmatically via `Config`:

```python
cfg = Config.load()
cfg.user_settings                 # full parsed file ({} if absent)
cfg.user_plugin_settings("boltz2")  # -> {"devices": "cuda", "recycling_steps": 3}
```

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
