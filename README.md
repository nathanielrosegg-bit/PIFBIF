# PIFBIF

**P**rotein **I**ntelligence **F**or **B**ioinformatics

[![CI](https://github.com/nathanielrosegg-bit/PIFBIF/actions/workflows/ci.yml/badge.svg)](https://github.com/nathanielrosegg-bit/PIFBIF/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![Python: 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/)

PIFBIF is an HPC-native protein knowledge aggregation and annotation framework
designed to collect, unify, enrich, and export biological information from
diverse protein databases and prediction tools.

The goal is simple:

> Enter a protein accession (UniProt or NCBI RefSeq), gene, organism, or
> proteome. Receive a complete
> machine-readable protein knowledge record ready for downstream bioinformatics,
> machine learning, structure prediction, docking, and protein engineering
> workflows.

## Vision

Most bioinformatics tools answer a single question:

UniProt stores annotations.
STRING stores interactions.
BRENDA stores kinetics.
InterPro stores domains.
SignalP predicts secretion.
BOLTZ predicts structures.
PPLM predicts protein-protein interactions.
HADDOCK docks complexes.

PIFBIF unifies these sources into a single reproducible framework:

```
         UniProt · InterPro · Pfam · STRING · KEGG · BRENDA
         AlphaFold · PDB/PDBe · MobiDB · OMA · IntAct · Reactome
         QuickGO · ChEMBL · ClinVar · Taxonomy · Europe PMC · OpenAlex · HPA
                                   │
                    light analyses + heavy predictors
                                   │
                                   ▼
                             ProteinRecord
                                   │
                                   ▼
        exports:  FASTA | JSON | MD | CSV | BOLTZ2 | PPLM | HADDOCK
```

Every datum carries its **source and fetch timestamp** (literature-traced),
and every record keeps full **provenance** — what ran, when, with what command
and environment.

## Features

- **Twenty database sources** — the curated six (UniProt sequence/CDS/GO/PTMs/
  variants/disease/references/localization, InterPro, Pfam, STRING
  interactions, KEGG pathways/reactions/EC, BRENDA kinetics) plus **fourteen
  key-free sources** verified against live APIs: AlphaFold DB (predicted models
  + pLDDT), RCSB PDB & PDBe (experimental structures), MobiDB (disorder), OMA
  (orthologs), IntAct (curated interactions), Reactome (pathways), QuickGO (GO
  evidence), ClinVar (clinical variants), NCBI Taxonomy (lineage), Europe PMC &
  OpenAlex (literature + citations), Human Protein Atlas (localization, human),
  and ChEMBL (drug targets + mechanisms) — all fetched in parallel with rate
  limiting, raw-response caching (7-day TTL), and per-source failure isolation.
- **Fallback query tiers** — Swiss-Prot → TrEMBL → UniRef90 → UniRef50 →
  UniParc, so PIFBIF works on well- *and* poorly-annotated organisms. No
  single anchor database.
- **Light analyses** — sequence/DNA stats, domain summary, GO/interaction/
  enzyme summaries, completeness score; FASTA input with expanded stats.
- **Universal plugin adapter** — one generic adapter (`pifbif/adapter.py`)
  runs any external tool from a declarative `adapter.yaml`; 20+ installable
  plugins (DeepLoc 2.1, SignalP 6.0, EffectorP, TargetP, ApoplastP, DeepTMHMM,
  SURFMAP, ChimeraX, EMBOSS, JackHMMER, fungiSMASH, …), each in its own
  conda environment.
- **Editable pipelines** — `pipelines/<name>.yaml` chain plugins and pass data
  between steps (`pifbif run <pipeline> <record|batch>`), with fail-fast
  validation, per-stage provenance (`io.json`), and failure quarantine.
- **Heavy structure chains** — BOLTZ2 monomer/dimer prediction → PPLM-Contact
  interface restraints → HADDOCK3 complex refinement, plus a benchmark
  orchestrator (blind/restrained/oracle docking, best-of-N seeds, known-complex
  validation) and an effector–genome scanner.
- **Multi-server fleet** — subdivide MSA and per-pair stages across machines
  (`--set use_fleet=true`), with a per-protein MSA cache that cuts HHblits
  work ~19× on batch runs.
- **Hardware-agnostic** — developed and verified on AMD ROCm and NVIDIA CUDA;
  GPU vendor is probed, not assumed. Single node, no Slurm.

## Installation

PIFBIF is **conda-only** (no pip):

```bash
conda env create -f environment.yml
conda activate pifbif
pip install -e .   # not needed if environment.yml already installs pifbif
```

See [INSTALL.md](INSTALL.md) for the full guide, including plugin
installation and per-machine configuration (`.pifbif.yaml`).

## Quickstart

```bash
# Gather a complete record for one accession (or NCBI RefSeq protein,
# gene/organism/FASTA file)
pifbif gather P68871                      # human hemoglobin beta
pifbif gather NP_000509.1                 # NCBI RefSeq -> resolved to UniProtKB
pifbif gather 9606 --limit 10             # up to 10 records for taxon 9606

# Inspect / export
pifbif show P68871 --format md
pifbif export P68871 --format fasta

# Manage plugins
pifbif plugins list
pifbif plugins install signalp6

# Run a pipeline on a record or a gather batch
pifbif run pipeline1 <record_or_batch_id> --set ppi_threshold=0.8
```

Outputs land in `exports/<record_id>/`; all intermediate state lives in
`cache/` (HTTP cache, records, MSA cache, downloads).

## CLI overview

| Command | What it does |
|---|---|
| `pifbif gather <query>` | Resolve accession/NCBI-protein/gene/organism/FASTA into ProteinRecords (+ batch id) |
| `pifbif show <record_id>` | Display a cached record (json/md) |
| `pifbif export <record_id>` | Export a record (fasta/json/csv/boltz2/pplm/haddock) |
| `pifbif plugins list/info/install/uninstall/new` | Plugin registry management |
| `pifbif run <pipeline\|plugin> <id>` | Run a pipeline or single plugin on a record/batch |
| `pifbif pipelines` | List available pipelines |
| `pifbif benchmark-gather` | Build a BM5 + effector-pair benchmark batch |
| `pifbif effector-gather <dir>` | Build an effector-scanner batch (effectors + genome FASTA) |
| `pifbif db-stage` | Stage the UniRef30 database locally for fast contact searches |
| `pifbif msa-precompute` | Precompute per-protein MSAs into the cache |
| `pifbif fleet-check` / `worker-exec` | Multi-server fleet preflight / worker dispatch |

## Architecture

Full design: [docs/architecture.md](docs/architecture.md) ·
build status: [docs/roadmap.md](docs/roadmap.md) ·
deployment: [DEPLOY.md](DEPLOY.md) ·
fleet operations: [docs/fleet-runbook.md](docs/fleet-runbook.md)

The core data model is a pydantic v2 `ProteinRecord`: identity, sequence/DNA,
localization (curated UniProt + predicted DeepLoc), domains, interactions,
enzymes/pathways, structures, artifacts, per-source provenance, and metadata.
Records are stored as canonical JSON in `cache/records/<record_id>/` with raw
API payloads alongside.

### Pipelines

| Pipeline | Orchestrator | Stages |
|---|---|---|
| `pipeline1` | `ppi_chain` | PPI scan → BOLTZ2 monomers + dimer → PPLM-Contact → HADDOCK3 |
| `pipeline_benchmark` | `benchmark_chain` | BM5 + effector-pair benchmark, blind/restrained/oracle docking, validation track |
| `Effector_scanner1` | `effector_scanner` | effector–genome PPI scan + restrained docking |

Pipelines are plain YAML — edit `pipelines/<name>.yaml` to chain your own
steps; any installed plugin can be a step via the universal adapter.

## Plugins and third-party licenses

**PIFBIF ships none of the third-party tools it orchestrates.** `pifbif
plugins install <name>` provisions each tool from its official source into its
own conda environment, and every tool remains under **its own license terms** —
you are responsible for complying with them. Notably:

- **SignalP 6.0** (portable version) is for academic users; **DeepTMHMM** is
  free for academic use (commercial server use requires a license) — both are
  obtained from DTU Health Tech directly (see the third-party notice in
  [INSTALL.md](INSTALL.md));
- **DeepLoc 2.1** is a DTU source distribution (free for all users per DTU,
  see their terms);
- **BRENDA** data access requires a free API token (`PIFBIF_BRENDA_TOKEN`);
- **BOLTZ2**, **PPLM**, **HADDOCK3**, **ChimeraX**, **EMBOSS**, and the other
  orchestrated tools carry their own (often non-commercial or academic)
  licenses — check each tool's terms before commercial use.

The PIFBIF framework code itself is Apache-2.0 (see [LICENSE](LICENSE)).

## Development

```bash
conda activate pifbif
pytest tests/          # offline suite (~354 tests, no live API calls)
ruff check .           # lint
```

Tests mock all HTTP; live-API integration tests are gated behind
`PIFBIF_LIVE_TESTS=1`. CI runs lint + the offline suite on every push.

## Citation

If PIFBIF contributes to a published result, please cite it — see
[CITATION.cff](CITATION.cff) (GitHub renders a **Cite this repository** button
from it).

```
PIFBIF: Protein Intelligence For Bioinformatics (v0.1.0)
Nathaniel Rose. https://github.com/nathanielrosegg-bit/PIFBIF
```

Individual tools whose predictions feed a record (SignalP, DeepLoc, BOLTZ,
PPLM, HADDOCK, …) must be cited per their own publications — record
provenance lists exactly which tools ran.

## License

Apache License 2.0 — see [LICENSE](LICENSE). You may use, modify, and
distribute PIFBIF (and derivatives) under its terms, including a patent grant.
