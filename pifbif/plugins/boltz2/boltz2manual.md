# Boltz-2 Manual

Boltz is a family of models for biomolecular interaction prediction. **Boltz-1**
was the first fully open-source model to approach AlphaFold3 accuracy.
**Boltz-2** is a new biomolecular foundation model that goes beyond AlphaFold3
and Boltz-1 by **jointly modelling complex structures and binding affinities** —
the first deep-learning model to approach the accuracy of physics-based
free-energy perturbation (FEP) methods while running ~1000x faster, making
accurate in silico screening practical for early-stage drug discovery.

All code and weights are released under the **MIT license** (free for academic
and commercial use).

> Source: [boltz README](https://github.com/jwohlwend/boltz),
> [Boltz-1](https://doi.org/10.1101/2024.11.19.624167),
> [Boltz-2](https://doi.org/10.1101/2025.06.14.659707).
> This box runs Boltz in the conda env `boltz_rocm7` (ROCm/AMD build; the
> manifest's canonical env name is `boltz2`, overridden per-machine in
> `.pifbif.yaml`).

## What it does

Given one or more biomolecules (proteins, DNA, RNA, small molecules), Boltz
predicts the 3D structure of the complex. Boltz-2 additionally predicts a
**binding affinity**:

- `affinity_probability_binary` (0–1) — probability the ligand is a binder;
  use it to separate binders from decoys (hit discovery).
- `affinity_pred_value` — `log10(IC50)` with IC50 in µM; use it to rank the
  affinity of known binders (hit-to-lead / lead optimisation).

## Installation

Boltz is a PyPI package. The recommended install is into a fresh environment:

```bash
pip install boltz[cuda] -U        # CUDA GPUs
pip install boltz -U              # CPU or non-CUDA (e.g. ROCm) GPUs
```

On this box the environment is `boltz_rocm7` (ROCm build, no `[cuda]` extra).

## Command line

The single subcommand is `predict`:

```bash
boltz predict <input> [OPTIONS]
```

`<input>` is a **YAML file**, a **FASTA file**, or a **directory** of such files
(for batched runs). The most useful options (from `boltz predict --help`):

| Option | Meaning | Default |
|--------|---------|---------|
| `--out_dir PATH` | Where to save predictions | required in practice |
| `--cache PATH` | Data/model cache dir | `~/.boltz` or `$BOLTZ_CACHE` |
| `--checkpoint PATH` | Model checkpoint | latest (Boltz-2) |
| `--devices INTEGER` | **Number** of devices to use | `1` |
| `--accelerator [gpu\|cpu\|tpu]` | Accelerator type | `gpu` |
| `--recycling_steps INTEGER` | Recycling iterations | `3` |
| `--sampling_steps INTEGER` | Diffusion sampling steps | `200` |
| `--diffusion_samples INTEGER` | Diffusion samples | `1` |
| `--max_parallel_samples INTEGER` | Parallel samples | — |
| `--output_format [pdb\|mmcif]` | Structure output format | `mmcif` |
| `--model [boltz1\|boltz2]` | Which model | `boltz2` |
| `--use_msa_server` | Use a remote MSA server | off |

> **Common pitfall:** `--devices` is an **integer count** (how many GPUs), not
> an accelerator name. The accelerator *type* is `--accelerator`. So a single
> GPU run is `--accelerator gpu --devices 1`. (`--devices cuda` is invalid.)

## Input format

### YAML (preferred)

```yaml
version: 1
sequences:
  - protein:
      id: A
      sequence: "MADQLTEEQIAEFKEAFSLF"
  - protein:
      id: [B, C]          # one sequence, two chains
      sequence: "AKLSILPWGHC"
  - rna:
      id: D
      sequence: "GCAUAGC"
  - ligand:
      id: E
      smiles: "CC1=CC=CC=C1"
constraints:              # optional
  - bond:
      atom1: [A, 1, CA]
      atom2: [A, 2, N]
  - pocket:
      binder: E
      contacts: [[B, 1], [B, 2]]
templates:                # optional
  - cif: /path/to/template.cif
properties:               # optional (Boltz-2 affinity)
  - affinity:
      binder: E
```

### FASTA

Each record header must encode the chain id and entity type:

```
> CHAIN_ID|ENTITY_TYPE|MSA_ID
SEQUENCE
```

where `ENTITY_TYPE` is one of `protein`, `dna`, `rna`, `ccd`, `smiles`.
A plain `>name` header is **not** accepted.

## Output

Predictions are written under `<out_dir>`:

```
<out_dir>/boltz_results_<name>/
    predictions/
        <name>_model_<rank>.<pdb|cif>     # rank 0 = top model
        <name>_model_<rank>_confidence.json
        <name>_model_<rank>_plddt.npz
        <name>_model_<rank>_pae.npz
```

`<name>` is the input file stem (e.g. `protein` for `protein.yaml`). The top
model is always `*_model_0.<ext>`.

## PIFBIF adapter

PIFBIF drives Boltz through `adapter.yaml`:

1. The record's sequence is supplied as a `value` input (default
   `record.sequence.seq`).
2. A `protein.yaml` is rendered into the workdir with the `sequences:` schema
   above (a single `protein` chain `A`).
3. `boltz predict protein.yaml --out_dir <output_dir> --accelerator gpu
   --devices 1 --recycling_steps 3 --output_format pdb` is run.
4. The named output `predicted_structure` is the top model
   `**/*_model_0.pdb` (PDB, so HADDOCK3 can consume it directly).

So a PIFBIF step looks like:

```yaml
- plugin: boltz2
  settings: {accelerator: gpu, devices: 1, recycling_steps: 3}
  inputs: {sequence: record.sequence.seq}
```

## Self-check

- `boltz --help` lists the `predict` subcommand.
- `boltz predict --help` shows the options above (confirm `--devices` is an
  integer and `--accelerator` is `gpu|cpu|tpu`).
- A run on a single-protein YAML produces
  `boltz_results_<name>/predictions/<name>_model_0.pdb`.
- `--output_format pdb` (not the default `mmcif`) is required for downstream
  HADDOCK3, which only accepts `.pdb` molecules.
