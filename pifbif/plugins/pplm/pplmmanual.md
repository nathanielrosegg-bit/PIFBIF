# PPLM Manual

**PPLM** (Paired Sequence Language Model) is a protein–pair language model that
learns directly from **paired sequences** through a novel attention architecture
that explicitly captures inter-protein context. Built on PPLM are three
prediction tools:

- **PPLM-PPI** — predict whether two proteins interact (interaction probability).
- **PPLM-Affinity** — estimate binding affinity between a receptor and ligand.
- **PPLM-Contact** — identify interface residue–residue contacts (needs heavy
  external tools; see below).

> Source: [PPLM README](https://github.com/junliu621/PPLM).
> Version 1.0 (03/25/2025), Copyright the Regents of the National University of
> Singapore. Authors: Jun Liu, Hungyu Chen, Yang Zhang.
> **License:** PolyForm Noncommercial License (non-commercial use only).
> Web server: <https://zhanggroup.org/PPLM/>.
> Citation: Liu, Chen & Zhang, *Nature Communications* (2026),
> [doi:10.1038/s41467-026-70457-5](https://doi.org/10.1038/s41467-026-70457-5).

## What it does

Given two protein **sequences** (FASTA), PPLM-PPI outputs a single interaction
probability in `[0, 1]`. PPLM-Affinity outputs a binding-affinity value.
PPLM-Contact outputs ranked interface contacts (requires PDB inputs plus
HH-suite3 / UniClust30 / CCMpred / LoadHHM / ESM-MSA).

## Installation

Linux, conda-based:

```bash
git clone https://github.com/junliu621/PPLM.git
cd PPLM
conda env create -f environment.yml     # env name: PPLM (python 3.9, torch 1.13)
conda activate PPLM
cd weights && bash download_weights.sh && cd ..
```

> **Note:** the conda environment is named **`PPLM`** (uppercase). The
> `environment.yml` declares `cudatoolkit 11.6.1`; on a non-NVIDIA box (this
> box is ROCm/AMD) the PPI model simply falls back to **CPU**, which is fine.

### Optional (PPLM-Contact only)

PPLM-Contact additionally requires, configured in `pplm_contact/config.py`:

1. **HH-suite3** — MSA search (`hhsuite_dir`).
2. **UniClust30** database — `UniRef_database`.
3. **CCMpred** — DCA (`ccmpred`; `chmod +x` the bundled copy).
4. **LoadHHM.py** — PSSM calculation.
5. **ESM-MSA** — feature generation (`esm_msa_model`).

These are large (~100 GB of databases + models) and are **not** needed for
PPLM-PPI / PPLM-Affinity / embeddings. PIFBIF therefore only provisions the
PPI path.

## Usage

All entry points are plain scripts run with the `PPLM` env's python.

### PPLM-PPI (the PIFBIF mode)

```bash
python run_pplm-ppi.py <seqA.fasta> <seqB.fasta>
```

Prints to stdout (writes **no** file):

```
Predicted interaction score: 0.9431089
```

The script takes two positional FASTA paths, an optional `--gpu_id`/`-gpu`
(default `0`), loads its weights from `weights/ppi_models.pkl` (relative to the
script), and averages predictions over the bundled ensemble of models.

### PPLM-Affinity

```bash
python run_pplm-affinity.py <receptor.fasta> <ligand.fasta>
# -> Predicted binding affinity: -7.6090136
```

### PPLM-Contact / Contact2

```bash
# heterodimer
python run_pplm-contact.py <prot1.pdb> <prot2.pdb> <out_dir>
# -> <out_dir>/<name>.pred_contact.txt  (ranked contacts)
python run_pplm-contact2.py <afm.pdb> <af3.pdb> <dmf.pdb> <out_dir>
```

### Embeddings / attention matrices

```bash
python run_pplm.py <seq1.fasta> <seq2.fasta> <out.pkl>
```

## PIFBIF adapter

PIFBIF drives **PPLM-PPI** through `adapter.yaml` + a wrapper:

1. Two `fasta` inputs: `seqA` (default `record.sequence.seq`) and `seqB`
   (the partner — supplied via `--set seqB=...` or a pipeline input).
2. A wrapper script is rendered into the workdir and run as
   `conda run -n PPLM python pplm_ppi_wrapper.py <seqA> <seqB> <output_dir>`.
3. The wrapper locates `run_pplm-ppi.py` under
   `$PIFBIF_ROOT/pifbif/plugins/pplm/source/` (populated by
   `pifbif plugins install pplm`), runs it, **captures stdout**, parses the
   `Predicted interaction score:` line, and writes `ppi_score.txt` (and the
   raw `ppi_stdout.txt`) to the output dir.
4. The named output `ppi_score` is `ppi_score.txt`.

So a PIFBIF step looks like:

```yaml
- plugin: pplm
  inputs:
    seqA: record.sequence.seq
    seqB: <partner sequence or fasta path>
```

> Because PPLM-PPI prints its result (it writes no file), the wrapper is what
> turns the stdout score into a captured artifact.

## Self-check

- `python run_pplm-ppi.py example/seq1.fasta example/seq2.fasta` (inside the
  `PPLM` env, after downloading weights) prints
  `Predicted interaction score: <float in [0,1]>`.
- The weights live at `weights/ppi_models.pkl` after `download_weights.sh`.
- A missing-weights run fails clearly (the script cannot load the model).
- PPLM-Contact additionally needs the optional tools above; PPI does not.
