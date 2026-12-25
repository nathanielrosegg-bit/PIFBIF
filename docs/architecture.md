# PIFBIF Architecture

> Full design for **PIFBIF** (Protein Intelligence For Bioinformatics).
> Supersedes the previous one-liner stub. The phased build plan lives in
> [`roadmap.md`](roadmap.md). Fixed constraints from the original planning
> handoff are listed in §2 and treated as binding.

---

## 1. Overview

PIFBIF is an HPC-native protein knowledge aggregation and annotation framework.
The user enters a protein accession, gene, organism, proteome, or local sequence
file and receives a complete, machine-readable **ProteinRecord** (and, for
multi-protein queries, a set of records with computed groupings) ready for
downstream bioinformatics, ML, structure prediction, docking, and protein
engineering.

Core idea: most tools answer one question (UniProt = annotations, STRING =
interactions, BRENDA = kinetics, InterPro/Pfam = domains, SignalP = secretion,
BOLTZ = structure, PPLM = PPIs, HADDOCK = docking, FoldSeek = structure
similarity). PIFBIF unifies these into a single reproducible, plugin-based
pipeline.

Focus areas (AGENTS.md): sequence analysis, structure prediction, interaction
prediction, plugin-based workflows, literature-traced data gathering, machine
learning, structural evolution and function.

### High-level flow

```
user -> PIFBIF plugin manager -> pifbif [COMMAND] [flags]
  -> resolve query (anchor/fallback tiers)
  -> gather data from databases via API (source plugins, parallel, cached)
  -> run light analyses + predictors (analysis plugins)
  -> merge into ProteinRecord (machine- + human-readable)
  -> display / export to user (exports/)
  -> user runs heavy work via
     pifbif run [PIPELINE|PLUGIN] [record_id]  (incl. structure-chain)
```

---

## 2. Fixed constraints (binding)

1. Data model approved in principle.
2. Plugin architecture approved; **every plugin inherits `BasePlugin`**.
3. **Heavy** = uses a **GPU** or **>25 GB storage**. Databases downloaded as a
   *source* or *analysis component* do **not** count toward the heavy threshold.
4. **Source and analysis both run by default**, producing human- and
   machine-readable data. **Export** is used by heavy plugins.
5. **No single anchor database** — must work on well- and poorly-annotated
   organisms. Prefer UniProt; UniRef/UniParc/lower-evidence UniProt acceptable.
6. Storage approach accepted.
7. Hardware is a **guideline**: must also run on AMD, newer NVIDIA (e.g. RTX
   6000 Pro Blackwell), or multiple GPUs.
8. Deployment target: **2× L40S + 2× A40** on a single node (guideline; the
   current dev box is an AMD RX 9070 XT + ROCm 7).
9. Heavy plugins must be **easily accessible and reproducible across machines**.

Always-respected (AGENTS.md): temp files only in `cache/`; user output only in
`exports/`; no Slurm assumptions; conda-only deployment; `pytest tests/` before
committing; primary package `pifbif/`; main config `pifbif/config.py`.

---

## 3. Data model (pydantic v2)

```
ProteinRecord
├── identity
│   ├── record_id            # UniProt accession if available, else hash(query)
│   ├── query                # {type: accession|gene|organism|file, value, organism?}
│   ├── organism             # {taxon_id, scientific_name, common_name, kingdom}
│   ├── gene                 # {primary, synonyms[]}
│   └── accessions           # {uniprot, pdb, refseq, ...}
├── sequence                 # AA: seq, length, md5, source_tier
├── dna                      # CDS from UniProt/GenBank: seq, length, gc, codon_usage
├── localization
│   ├── standard             # UniProt (curated) — the STANDARD source; null if UniProt off/unavailable
│   └── predicted            # DeepLoc 2.1 (predicted) — ADDITIONAL, if available; null otherwise
├── membrane_type            # DeepLoc: transmembrane|peripheral|lipid-anchored|soluble
├── signal_peptide           # SignalP 6.0: present, position, type
├── flags                    # other grouping flags (dict name→value), extensible
├── annotations
│   ├── function[]           # GO terms + free text
│   ├── subcellular_location[]
│   ├── domains[]            # InterPro + Pfam: id, name, start, end, method, db
│   ├── ptms[]  ·  variants[]  ·  disease[]
├── interactions[]           # partner, score, evidence, source: STRING | PPLM
├── enzyme                   # EC, KEGG reaction/pathway, BRENDA kinetics (kcat, Km, pH, temp)
├── pathways[]               # KEGG / Reactome
├── references[]             # pmid, doi, title, authors, year, citation
├── structures
│   ├── monomers[]           # BOLTZ2: path, method, confidence
│   └── complexes[]          # HADDOCK3: path, partners, score
├── structural_homologs[]    # FoldSeek: similar structures (id, similarity, ...)
├── artifacts                # {plugin: [paths]} — produced files
├── analysis                 # light-analysis output (see §7)
├── provenance               # per source/plugin: status, url/cmd, version, fetched_at, raw_hash, duration, error
└── meta                     # record_version (schema), created_at, pifbif_version
```

- **Every datum carries `source` + `fetched_at`** (literature/citation tracing).
- **Localization:** UniProt is the **standard** (primary, curated) source.
  DeepLoc 2.1 is **additional** (predicted) when available. The grouping flag
  `loc` = `localization.standard` if present, else `localization.predicted`.
  UniProt can be turned off manually (`enabled` flag / `--exclude uniprot`); when
  off, `standard` is null and grouping falls back to `predicted`.
- **Cohorts/groupings are computed on the fly** from record flags (v1: group by
  `localization`). There is **no stored Cohort entity** — a multi-protein query
  yields a set of `ProteinRecord`s, and groupings are derived from their flags.
- Machine-readable: canonical JSON (schema-versioned). Human-readable: Markdown.
- Storage: `cache/records/<record_id>/` (`record.json` + `raw/<source>.json`);
  user-facing copies → `exports/`.

---

## 4. Plugin system

`BasePlugin` (ABC, pydantic-compatible): `name`, `version`, `kind`
(`source | analysis | export | heavy`), `requires_gpu`, `min_storage_gb`,
`conda_env`, `requires` (python / gpu vendor / cuda-rocm), `command`, `input`,
`output`, and abstract `run(record, ctx) -> PluginResult`.

- **Manifest** (`plugin.yaml`) per plugin dir — the source of truth for env +
  requirements.
- **Discovery:** built-ins in `pifbif/plugins/`; user plugins dropped into
  `plugins/` **or** referenced from `plugins/plugins.yaml`
  (`- path: /abs/path/to/plugin`).
- **Runner:** in-process if the plugin runs in the main env; otherwise a
  subprocess via `conda run -n <env> <command>`, inputs from `cache/`, outputs to
  `cache/`, provenance recorded (exact command, env fingerprint, plugin version).
- **Conda envs:** use the named env if present; otherwise **auto-create** it
  at run time — env-only (declared packages/channels → `env_file` → minimal
  python env, plus pip requirements; specs needing clones/downloads defer to
  `pifbif plugins install`) — gated by the reserved `auto_create_envs`
  settings and `--no-auto-create-env`, with the GPU/disk preflight checks
  running first and creation output captured to `cache/logs/`. Compatibility
  is reported (python version, NVIDIA vs AMD GPU, CUDA/ROCm).
- **Artifact passing:** a plugin's output files are tracked in
  `record.artifacts` and consumable by downstream plugins (enables the heavy
  chain).
- **Heavy declaration:** `kind="heavy"` + metadata; the runner checks GPU (probe
  `nvidia-smi`/`rocm-smi`, overridable), free disk, and conda deps before
  running.

---

## 5. Query resolution (no hard anchor)

1. Accession-shaped input → direct UniProt entry lookup.
2. NCBI RefSeq protein accession (`NP_`/`XP_`/`WP_`/`YP_`/`ZP_`/`AP_`) →
   identity resolution (`pifbif/resolve.py`): `xref:refseq-<acc>` search first,
   then the sequence bridge (NCBI efetch → md5 → UniParc `checksum:` →
   `uniProtKBAccessions`, same-organism reviewed preferred). Unresolved inputs
   keep the fetched NCBI sequence (tier `ncbi`) — sequence-keyed sources still
   run, UniProt-keyed ones skip cleanly.
3. Gene name (+ optional organism) → UniProt search, reviewed first.
4. FASTA file → anchor on a header-declared accession (`sp|ACC|`/`tr|ACC|`);
   otherwise sequence md5 → UniParc checksum → UniProtKB fallback.
5. Organism / proteome → batch, capped by `--limit` (default **3**,
   **0 = all**).

Fallback tiers: **Swiss-Prot → TrEMBL → UniRef90 → UniRef50 → UniParc**, plus
the NCBI-fetched tier for unresolved RefSeq inputs. The tier
used is recorded in `sequence.source_tier` + provenance. Sources that cannot be
queried at a low tier are marked `skipped` in provenance — the record still
stands.

---

## 6. Sources (twenty)

| Source | Fetches | Notes |
|---|---|---|
| UniProt | sequence, gene, organism, GO/function, PTMs, variants, disease, references, **CDS**, **standard localization** | anchor; `fields=` to trim payload; **toggleable** (`enabled` flag + `--exclude uniprot`) |
| InterPro | domain summary + per-entry detail (cap 25) | `/api/protein/uniprot/<acc>/entry` |
| Pfam | family/HMM hits | separate source plugin alongside InterPro |
| STRING | top-100 interactions by combined score | needs taxon id; free API |
| KEGG | gene → pathways/reactions/EC | **serialized** (~1 req/s rate limit) |
| BRENDA | kcat/Km, pH/temp optima, substrates | token-gated (`PIFBIF_BRENDA_TOKEN`); free-tier limits to verify |

### Key-free sources added 2026-12 (verified live; status catalog in `docs/databases.md`)

| Source | Fetches | Record fields |
|---|---|---|
| AlphaFold DB | predicted-model metadata, pLDDT stats, file URLs | `alphafold` |
| RCSB PDB | UniProt→PDB mapping + entry summaries (method, resolution, ligands) | `pdb_entries` |
| PDBe | best experimental structures per chain (coverage) | `pdb_entries` |
| MobiDB | intrinsic-disorder regions | `disorder` |
| OMA | orthologs (species, OMA/HOG groups) | `orthologs` |
| IntAct | curated binary interactions (PSICQUIC → MITAB) | `interactions` |
| Reactome | pathway membership (via UniProt Reactome xrefs) | `pathways` |
| QuickGO | GO annotations with evidence codes | `function` |
| ClinVar | clinical variants + interpretations | `variants`, `disease` |
| NCBI Taxonomy | lineage / rank | `organism` |
| Europe PMC | literature references | `references` |
| OpenAlex | literature + citation counts | `references` |
| Human Protein Atlas | subcellular location + disease involvement (human only) | `subcellular_location`, `disease` |
| ChEMBL | drug targets + mechanisms (max phase) | `drug_targets` |

All sources share: timeout/retries/backoff from `HttpConfig`, `min_interval`
rate limiting, raw-response caching, and **failure isolation** (one source
failing never kills the pipeline; it lands in provenance as `error`).

---

## 7. Analysis layer (two tiers)

- **Light** (in-process, always runs): DNA + amino-acid sequence stats, domains
  (InterPro + Pfam), GO summary, interaction summary, enzyme summary,
  completeness score.
- **Predictors** (heavy, own conda envs + GPU, **run by default**; skipped +
  recorded in provenance if env/GPU unavailable):
  - **DeepLoc 2.1** — subcellular localization (**additional/predicted**,
    complements the UniProt standard), membrane type, sorting signals.
  - **SignalP 6.0** — signal peptide (presence, position, type).
- **Sequencing stats** (when input is a local FASTA/FASTQ file): **Expanded**
  set — FASTA: length, GC, N50, sequence count; FASTQ: read count, mean/median
  length, GC, mean quality, base composition, adapter/quality flags — **plus
  epigenetic context if available**.

---

## 8. Export layer (all → `exports/`)

- `record.json` (canonical), `record.md` (human-readable)
- `sequence.fasta`
- `interactions.csv`, `references.csv`, `domains.csv`
- Heavy artifacts: predicted structures (mmCIF/PDB), PPI results, docking
  complexes, structural homologs — each tracked in `record.artifacts`
- `exports/<record_id>/manifest.json`: files, timestamps, plugin versions, env
  fingerprint

---

## 9. CLI

```
pifbif gather <query>
    [--organism TAXON]
    [--limit N]                    # default 3; 0 = all
    [--plugins a,b,c]             # include; default = all enabled
    [--exclude a,b]               # exclude (e.g. --exclude uniprot)
    [--formats json,md,fasta,csv] # default json,md,fasta,csv
    [--force] [--no-cache] [--verbose]
pifbif show <record_id> [--format json|md]
pifbif export <record_id> [--format fasta|json|csv|boltz2|pplm|haddock]
pifbif plugins [list|info <name>|install <path>]
pifbif run <pipeline> <record_id> [--set key=value]...
pifbif run <plugin> <record_id> [--set key=value]...
pifbif run structure-chain <record_set> --group location --members <locs> [--skip stage]
pifbif pipelines
```

Defaults are overridable via flags (which plugins run, which formats in/out).
`run` checks pipeline names before the plugin registry, so a pipeline and a
plugin may not share a name.

---

## 10. Pipelines and the universal adapter

Heavy multi-step work is expressed as **pipelines**: editable
`pipelines/<name>.yaml` files that chain plugins and feed data between
steps. `pifbif run <pipeline> <record_id>` dispatches to the pipeline
runner before the plugin registry is consulted.

### Pipeline definition

```yaml
name: pipeline1
description: BOLTZ2 monomer -> HADDOCK3 refinement
steps:
  - plugin: boltz2
    settings: {devices: cuda, recycling_steps: 3}
    inputs: {sequence: record.sequence.seq}
  - plugin: haddock3
    inputs:
      receptor: boltz2.outputs.predicted_structure
      ligand: record.accessions.pdb[0]
```

- Each step: `plugin` (registry name), optional `as:` alias (lets one
  plugin appear twice), `inputs:` (step inputs), `settings:` (per-step
  plugin settings).
- Input refs: `record.<path>` (record field, checked at step run),
  `<alias>.outputs.<name>` (named output of an upstream step), `$var`
  (resolved from `--set`), or a literal.
- External steps **require** an `adapter.yaml` (named outputs are the
  step-to-step data contract). Fail-fast validation — unknown plugins,
  external steps without an adapter, bad refs, unknown `$var`s — runs
  before any step executes.
- Steps run serially. A failed step stops the pipeline, quarantines its
  generated files to `cache/failures/`, and the record is still saved
  (partial in-process work + provenance kept).
- Per-run exports land in `exports/<record_id>/<pipeline>/`.

### The universal adapter (`pifbif/adapter.py`)

One generic adapter runs any external plugin from its
`pifbif/plugins/<name>/adapter.yaml` — no plugin-specific code:

- `binary` + `args` (with `{input_dir}`, `{output_dir}`, `{input:name}`,
  `{setting:name}` placeholders) build the command, run as
  `conda run --no-capture-output -n <env> <binary> <args…>`.
- `inputs:` are materialized into the step workdir. Types: `file`
  (existing path used as-is), `pdb` (existing file path used as-is, or a
  bare PDB id fetched from RCSB), `fasta`, `json`. `renders:` expand
  template files (`{{input:<name>}}` / `{{setting:<name>}}`
  placeholders) into the workdir.
- `outputs:` are captured automatically to `<workdir>/io.json`
  (`auto: true` captures the whole output dir; `named:` globs expose
  named outputs to downstream steps).
- Each `io.json` records the exact command, merged settings, duration,
  and env fingerprint; a `ProvenanceEntry` is recorded on the record
  (source = step alias).
- Settings precedence: `--set` > pipeline step `settings:` >
  `PIFBIF_ROOT/.pifbif.yaml` > `adapter.yaml` `defaults:` > tool
  defaults (see [`settings.md`](settings.md)).
- A failed step quarantines its generated files to `cache/failures/`
  and reports `failures_dir` in the step result.

### Per-machine conda env override

The manifest `conda_env` is canonical (the deployment target), but the
env name is machine-dependent. `PIFBIF_ROOT/.pifbif.yaml` overrides it
per machine with the reserved key `plugins.<name>.conda_env`, resolved
at plugin construction so every call site (install check, preflight,
adapter, CLI display) reads the effective env:

```yaml
plugins:
  boltz2:
    conda_env: boltz_rocm7    # ROCm dev box; manifest says boltz2 (CUDA)
```

It is a reserved key, not a plugin setting — it never enters the
settings stack.

---

## 11. Heavy chain (on request only — it is heavy)

`structure-chain` composes four heavy plugins with artifact passing, operating
on a flag-computed subgroup (v1: by `localization`). Each stage is independently
runnable and skippable. **Runs only on request**, not as part of the default
`gather`.

1. **BOLTZ2** → predicted **monomer** structures for the specified subgroup
   (query + its in-group interactors). Prediction is **very modular** — targets
   specified subgroups of the query result, groupable by location (v1), and
   later co-expression / MS/MS / other guidelines.
2. **PPLM** → PPI predictions on **pre-filtered** likely interactors (not
   all×all): STRING candidates → filter by **cellular localization** (DeepLoc)
   + **literature** support → shortlist → PPLM. (Filter is STRING+loc+lit for
   now; future-changeable.) PPLM-Contact additionally yields interface residue
   contacts used as HADDOCK3 restraints.
3. **HADDOCK3** → **refined multimer/complex** predictions from BOLTZ2
   structures + PPLM binding parameters (PPLM-Contact interface contacts →
   HADDOCK3 restraints).
4. **FoldSeek** → fast **structural similarity search** on the predicted
   structures (monomers + complexes) against a reference structure database
   (downloaded as an analysis component — does not count toward the heavy
   threshold per §2.3). Adds structural homologs / evolutionary context
   (`record.structural_homologs`). CPU-based, own conda env.

### Known local tooling (dev box)

- `boltz_rocm7` conda env: `boltz 2.2.1` + `torch 2.9.1+rocm7.2.1` (working
  BOLTZ2 on the AMD RX 9070 XT).
- `PPLM` conda env + repo at `~/projects/PPLM`: `run_pplm-ppi.py seqA seqB
  [-gpu N]`, `run_pplm-contact.py`, `run_pplm-affinity.py` (fair-esm based).

---

## 12. Caching & concurrency

- `cache/http/<sha1(url+params)>.json` with `fetched_at`; **TTL 7 days**.
- `cache/records/<record_id>/` for records + raw payloads.
- ThreadPoolExecutor (~5 workers) across sources; per-source rate limiting;
  KEGG serialized; failure isolation per source.
- `--force` / `PIFBIF_NO_CACHE` bypass; re-runs idempotent within TTL.

---

## 13. Packaging (conda-only)

- `pyproject.toml`: `pifbif` 0.1.0, entry point `pifbif = pifbif.cli:main`;
  deps `requests`, `typer`, `pydantic`; dev `pytest`.
- Pinned `environment.yml` (Python 3.11+). **No pip anywhere.**
- Per-plugin `environment.yml` files for heavy/plugin envs.
- `config.py` carries `UniProtConfig.enabled: bool = True` (so UniProt can be
  turned off, consistent with KEGG's toggle).

---

## 14. Testing

- pytest; HTTP mocked via recorded fixtures in `tests/fixtures/` — **no live
  API calls by default**.
- Coverage: config resolution, record serialization round-trip, anchor-tier
  logic, registry, per-source parsing, analysis math, CLI smoke tests.
- Live integration tests gated behind `PIFBIF_LIVE_TESTS=1`.
- Per AGENTS.md: run `pytest tests/` before committing.
