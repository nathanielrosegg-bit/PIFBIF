# Adding a new plugin

PIFBIF plugins are declared by a `plugin.yaml` manifest in their plugin
directory. The registry discovers plugins in this order:

1. built-in in-process modules in `pifbif/plugins/` (each exposing a
   `BasePlugin` subclass),
2. manifest-based plugins: `plugin.yaml` in `pifbif/plugins/<name>/`
   (built-in) and `plugins/<name>/` (user plugins),
3. paths listed in `plugins/plugins.yaml` (`- path: /abs/path/to/plugin`).

## Quick start

```
pifbif plugins new <name>
```

This scaffolds `pifbif/plugins/<name>/plugin.yaml` from
`pifbif/plugins/TEMPLATE/plugin.template.yaml` (the template is named
`plugin.template.yaml` on purpose, so registry discovery ignores it).
The scaffold validates the name (lowercase, starting with a letter,
`[a-z0-9_-]`) and refuses to overwrite an existing plugin or directory.

Then:

1. Edit the manifest: `description`, `kind`, `command`, and the `install:`
   spec (the template comments show all four install types).
2. `pifbif plugins info <name>` — verify the manifest loads and shows the
   install spec.
3. `pifbif plugins install <name>` — provision best-effort and write the
   install marker.
4. `pifbif run <name> <record_id>` — run it on a cached record.

## Manifest fields

| field | meaning |
|---|---|
| `name` | unique plugin name (lowercase) |
| `version` | tool version |
| `kind` | `source` \| `analysis` \| `export` \| `heavy` |
| `description` | one-line summary |
| `conda_env` | conda env for external plugins (required with `command`); overridable per machine via `PIFBIF_ROOT/.pifbif.yaml` (see below) |
| `command` | entry command run via `conda run -n <env> <command>` |
| `module` | in-process module (e.g. `pifbif.plugins.uniprot`) |
| `requires_gpu` | bool — gates the GPU preflight |
| `min_storage_gb` | disk footprint for the preflight |
| `default` | run by default in `pifbif gather` |
| `install` | install spec (below) |

Unknown keys are preserved in `extra` and never break loading.

## Adapter config (`adapter.yaml`)

External plugins with an `adapter.yaml` in their plugin dir run through
the universal adapter (`pifbif/adapter.py`) instead of the legacy
`command` contract. **Pipelines require it** — named outputs are the
step-to-step data contract.

```yaml
binary: boltz
args:
  - predict
  - "{input_dir}/protein.yaml"
  - --out_dir
  - "{output_dir}"
  - --devices
  - "{setting:devices}"
defaults:
  devices: cpu
  recycling_steps: 20
inputs:
  - name: sequence
    type: fasta
    default: record.sequence.seq
    dest: "{input_dir}/seq.fasta"
renders:
  - template: templates/protein.yaml.tmpl
    dest: "{input_dir}/protein.yaml"
outputs:
  auto: true
  named:
    - name: predicted_structure
      glob: "{output_dir}/**/*_model_0.cif"
```

| field | meaning |
|---|---|
| `binary` | executable run inside the conda env |
| `args` | argv template; `{input_dir}`, `{output_dir}`, `{input:name}`, `{setting:name}` placeholders |
| `defaults` | default plugin settings (lowest precedence in the settings stack) |
| `inputs` | `name` + `type` (`file`, `pdb`, `fasta`, `json`); optional `default` ref and `dest` path; materialized into the step workdir |
| `renders` | template files (`{{input:<name>}}` / `{{setting:<name>}}` placeholders) rendered into the workdir |
| `outputs` | `auto: true` captures the whole output dir; `named:` globs expose named outputs to downstream pipeline steps |

Input types: `file` uses an existing path as-is; `pdb` uses an existing
file path as-is **or** fetches a bare PDB id from RCSB; `fasta`/`json`
write the value to a file.

Each run writes `<workdir>/io.json` (exact command, merged settings,
outputs, duration, env fingerprint, `failures_dir` on failure). Settings
precedence: `--set` > pipeline step `settings:` > `PIFBIF_ROOT/.pifbif.yaml`
> `defaults:` > tool defaults (see [`settings.md`](settings.md)). A failed
step quarantines its generated files to `cache/failures/`.

## Per-machine conda env override

The manifest `conda_env` is canonical (the deployment target), but the
env name is machine-dependent — e.g. the ROCm dev box runs boltz2 in
`boltz_rocm7` while the CUDA deployment box uses `boltz2`. Override it
per machine in `PIFBIF_ROOT/.pifbif.yaml` with the reserved key
`plugins.<name>.conda_env`:

```yaml
plugins:
  boltz2:
    conda_env: boltz_rocm7
```

It is resolved at plugin construction, so every call site (install
check, preflight, adapter, CLI display) reads the effective env
automatically. It is a reserved key, not a plugin setting — it never
enters the settings stack.

## Install spec (`install:`)

`pifbif plugins install <name>` provisions best-effort (never fatal) and
always writes the install marker `pifbif/plugins/<name>/installed.json`
(including any failure notes).

| `type` | what the installer does |
|---|---|
| `git` | clone `url` (optionally `ref`) into `pifbif/plugins/<name>/source/`; create the conda env from `env_file` (plugin dir, then clone) or a minimal python env; `pip install -e` the clone if it has `pyproject.toml`/`setup.py` |
| `conda` | `conda env create -n <env> -c <channels> <packages>` (or from `env_file` when no packages are declared) |
| `download` | fetch `url` into `cache/downloads/<name>/`, extract the archive, create an empty env, copy `binary` into the env's `bin/` |
| `manual` | no automated provisioning; the marker is recorded only (`url` is a reference page) |

Fields: `type`, `url`, `ref`, `env_file`, `packages`, `channels`, `binary`,
`size_gb`, `notes`.

## Uninstall

```
pifbif plugins uninstall <name>          # remove the install marker
pifbif plugins uninstall <name> --purge  # also remove the conda env, clone and downloads
```
