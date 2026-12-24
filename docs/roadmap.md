# PIFBIF Roadmap

> Phased build plan. See [`architecture.md`](architecture.md) for the full
> design. Status legend: ⬜ not started · 🚧 in progress · ✅ done.

## Phases

| Phase | Deliverable | Status |
|---|---|---|
| P0 | Packaging + skeleton (`pyproject.toml`, `environment.yml`, `__init__.py`, CLI) | ✅ |
| P1 | Data model (pydantic) + serialization — incl. `structures`, `structural_homologs`, `artifacts`, provenance | ✅ |
| P2 | HTTP client + caching + `BasePlugin` + registry + manifest + conda-env handling (compatibility ✅, run-time auto-create ✅) | ✅ |
| P3 | Sources: UniProt(+CDS, toggleable) → InterPro → Pfam → STRING → KEGG → BRENDA | ✅ |
| P4 | Analysis (light) + sequencing stats (FASTA ✅ / FASTQ ⬜) | 🚧 |
| P5 | Exports: json, md, fasta, csv | ✅ |
| P6 | CLI: `gather --limit/--plugins/--formats`, `show`, `export`, `plugins`, `run` | ✅ |
| P7 | Local file input (FASTA ✅ / FASTQ ⬜) | 🚧 |
| P8 | External plugins: 16 installable plugins — default predictors DeepLoc 2.1 + SignalP 6.0, plus 14 opt-in plugins (EffectorP, DeepTMHMM, TMBed, TargetP, ApoplastP, Chimerax, GETAREA, FrustratometeR, SURFMAP 2.2.0, fungiSMASH, Caretta, JackHMMER, TaxonKit, EMBOSS). Each has a `plugin.yaml` manifest + install spec; `pifbif plugins install <name>` provisions it, and once installed it is runnable via `pifbif run <name> <record>` | ✅ |
| P9 | **Universal adapter + pipeline runner** — one generic adapter (`pifbif/adapter.py`) driven by per-plugin `adapter.yaml` (CLI flags, inputs, outputs, templates); auto I/O capture to `io.json`; editable `pipelines/<name>.yaml` chain plugins and feed data between steps; `pifbif run <pipeline> <record>` (+ `--set`); failure quarantine to `cache/failures/`; exports to `exports/<record>/<pipeline>/` | ✅ |
| P10 | **BOLTZ2** — monomer structures (modular, subgroup-targeted) | ✅ |
| P11 | **PPLM** — pre-filtered PPIs (STRING + localization + literature) + PPLM-Contact restraints | ✅ |
| P12 | **HADDOCK3** — refined complexes (BOLTZ2 structures + PPLM params) | ✅ |
| P13 | **FoldSeek** — structural similarity search on predicted structures | ⬜ |
| P14 | Tests + full `docs/architecture.md` | ✅ |
| P15 | Later: BAM/SAM + MS/MS input, co-expression + MS/MS grouping, structural domain topology, epigenetic context | ⬜ |
| P16 | Suggestions: per-record next-step suggestions (missing data, plugins to run, follow-up queries) | ⬜ |

The `structure-chain` composite command spans P10–P13 (it is itself a pipeline
defined in `pipelines/structure-chain.yaml` once the heavy plugins land).

## Current state (2026-09-30)

- P0–P1 and P3–P6 are built and covered by offline tests (`pytest tests/`):
  `tests/test_models.py` (data model) and `tests/test_plugin.py` (plugin
  discovery + CLI command smoke tests with a mocked UniProt anchor).
- P2 is complete for in-process and external (conda-env) plugins: preflight
  checks, `conda run` subprocess contract, env fingerprinting, and run-time
  auto-create of missing envs (`install.ensure_plugin_env` /
  `runner.ensure_run_env`): env-only provisioning from the install spec
  (no clones/downloads/marker), GPU+disk gates first, config
  (`auto_create_envs`, per-plugin) + `--no-auto-create-env` control, logs in
  `cache/logs/`. `pifbif gather` never provisions mid-run. Tests:
  `tests/test_auto_create_env.py`, `tests/test_install.py`. See
  [`settings.md`](settings.md).
- P4/P7: FASTA input and sequence/DNA stats work; FASTQ (input + stats) is
  the remaining gap.
- P8 is complete: 16 external plugin manifests
  (`pifbif/plugins/<name>/plugin.yaml`) with standardized install specs
  (git 6 / conda 5 / download 4 / manual 1), `pifbif plugins
  list/info/install/uninstall/new`, and `pifbif run <plugin> <record>` gated
  on install state (marker file `installed.json`; conda envs, clones and
  downloads are provisioned best-effort). All 16 are installed and verified:
  git (Caretta, EffectorP, TMBed, TargetP, SURFMAP, ApoplastP — TargetP LFS
  + real prediction run, ApoplastP 29-protein run), conda (TaxonKit, Emboss,
  FrustratometeR, fungiSMASH, JackHMMER), download (ChimeraX, DeepLoc 2.1,
  SignalP 6.0, DeepTMHMM — local DTU archives; SignalP 29/29 CPU, DeepLoc
  2.1 + DeepTMHMM `--help`), manual (GETAREA5 env + marker).
  Per-plugin tests: `tests/test_optional_plugins.py`; install-module tests:
  `tests/test_install.py` (offline, incl. `file://` download + source-
  distribution flows).
- The install pipeline is complete for all four types (git / conda /
  download / manual) and testable end-to-end: the manual flow now creates
  the env and exposes a declared `entry` shim or `binary` from
  `source/` (notes record the remaining manual steps). Four install-flow
  test plugins are scaffolded (not installed): BOLTZ2 (conda, user-provided
  `environment.yaml`), esmfold (git), mmseqs2 (download, static binary),
  alphafold2 (manual). Test with `pifbif plugins install <name>`.
- P9 is complete: the universal adapter + pipeline runner. One generic
  adapter (`pifbif/adapter.py`) runs any external plugin from its
  `pifbif/plugins/<name>/adapter.yaml` (no plugin-specific code); inputs and
  outputs are captured automatically to `<workdir>/io.json`; editable
  `pipelines/<name>.yaml` files chain plugins and feed data between steps
  (`pifbif run <pipeline> <record>`, `--set` overrides); a failed step stops
  the pipeline and quarantines its generated files to `cache/failures/`.
  `adapter.yaml` + templates land for BOLTZ2 and HADDOCK3, with
  `pipelines/pipeline1.yaml` (BOLTZ2 → HADDOCK3) as the first real pipeline.
  Per-plugin settings resolve through a documented precedence stack
  (`--set` > pipeline step > `PIFBIF_ROOT/.pifbif.yaml` > adapter defaults),
  and the conda env name is overridable per machine
  (`plugins.<name>.conda_env` in `.pifbif.yaml`).
- P14: `docs/architecture.md` is written; recorded live-API payloads in
  `tests/fixtures/` are still outstanding.
- Plugin-system fixes landed with the tests: `BasePlugin.requires` was a
  leaked `FieldInfo` (broke `pifbif plugins`), and `PluginManifest.load`
  mis-iterated pydantic v2 `model_fields` (broke all manifest discovery).

## Current state (2026-10-17)

- **P10–P12 are built** as three heavy-chain orchestrators on a shared
  `HeavyChainBase` (`pifbif/plugins/heavy_base.py`):
  - `ppi_chain` (`pipelines/pipeline1.yaml`) — PPI scan → BOLTZ2 monomers +
    dimer → PPLM-Contact → HADDOCK3 (monomers + dimer).
  - `benchmark_chain` (`pipelines/pipeline_benchmark.yaml`) — BM5 +
    same-organism effector-pair benchmark with blind/restrained/oracle
    docking, best-of-N seeds, and a known-complex validation track.
  - `effector_scanner` (`pipelines/Effector_scanner1.yaml`) — effector–genome
    PPI scan + restrained docking.
  All heavy stages (BOLTZ2, PPLM-Contact, HADDOCK3) run through the universal
  adapter (`adapter.run_step`), giving `io.json` provenance, per-stage
  timeouts, and failure quarantine for free.
- **Performance:** per-protein MSA cache (`cache/msa/`, keyed by sequence
  md5 + UniRef30 release) cuts HHblits work ~19× (368 unique proteins behind
  6,964 pairs); BOLTZ2 now receives real MSAs (recompute-on-change); UniRef30
  is a per-worker setting with a fast local stage (`pifbif db-stage`);
  throttled incremental exports; TTL-cached env checks.
- **Multi-server fleet** (`pifbif/fleet.py`): a configurable worker fleet
  (`.pifbif.yaml` `fleet:` section) subdivides MSA + per-pair stages across
  machines (control node = the invoking machine). `pifbif worker-exec` runs
  one item on a worker; `pifbif fleet-check` is the preflight. Opt-in per
  run with `--set use_fleet=true`. See `docs/fleet-runbook.md`.
- **Scientific validity:** HADDOCK3 seed is a setting (default 1, evidence
  from BM5) with best-of-N; a 4-complex effector–host validation set
  (`data/effector_validation.json`, `benchmark-gather --validation`) gives
  ground-truth docking quality; per-stage durations are recorded in the
  manifest; the summary reports the MSA source per entry.
- **Quality:** `ruff` is configured (`pyproject.toml`) and the offline suite
  is 354 tests; a CI workflow (`.github/workflows/ci.yml`) is staged, inert
  until the repo is `git init`-ed (deferred).

## Build notes

- Implementation order follows phase order (dependency order): packaging →
  data model → `BasePlugin` + registry → sources → analysis → exports → CLI →
  file input → predictors → heavy chain.
- Every phase lands with tests (`pytest tests/` must pass before the phase is
  marked ✅).
- Live API endpoints are verified during P3 (fixtures recorded in
  `tests/fixtures/` for offline tests).

## Assumptions (flag if wrong)

Python 3.11+ (dev box runs 3.13) · `typer` CLI · `requests` HTTP · `pydantic`
v2 · Markdown human-readable · `record_id` = canonical accession · TTL 7 days
· ~5 concurrent source workers · KEGG serialized.

## Explicitly deferred / TBD

- PPLM→HADDOCK3 hand-off: **resolved** — PPLM-Contact interface contacts become
  HADDOCK3 restraints (exact restraint mapping worked out in P12).
- Epigenetic context (if available).
- Co-expression + MS/MS grouping (P15).
- BAM/SAM + MS/MS input (P15).
- Structural domain topology (P15).
- BRENDA free-tier limits (verify in P3).
- DeepLoc 2.1 / SignalP 6.0 have **no public REST API** (verified) — both run
  locally as heavy plugins with their own conda envs + GPU + model weights.

## Environment notes (dev box)

- AMD Radeon RX 9070 XT (16 GB, gfx1201) + ROCm 7.2.1; no NVIDIA driver.
- Existing conda envs: `boltz_rocm7` (boltz 2.2.1 + torch-rocm), `PPLM`
  (fair-esm 2.0.0, python 3.9), plus `boltz2` (CUDA build, for NVIDIA boxes).
- PPLM repo: `~/projects/PPLM` (`run_pplm-ppi.py`, `run_pplm-contact.py`,
  `run_pplm-affinity.py`).
