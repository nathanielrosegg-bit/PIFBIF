# Where we are

## Big picture
PIFBIF (`/home/gamma/projects/PIFBIF`, conda env `pifbif`) is at the end of **P8**: the plugin system is built, all 16 core external plugins are installed and verified at Level 1 (install + standalone verify), and the **install pipeline is complete for all four install types** (git / conda / download / manual) — ready for you to test manually.

## Plugin inventory (20 external + 7 built-in)

| Group | Plugins | State |
|---|---|---|
| **git (6)** | caretta, effectorp, tmbed, targetp, surfmap, apoplastp | installed ✅ (targetp: LFS + real prediction run; apoplastp: 29-protein run rc=0) |
| **conda (5)** | taxonkit, emboss, frustratometer, fungismash, jackhmmer | installed ✅ |
| **download (4)** | chimerax, deeplloc2, signalp6, deeptmhmm (local DTU archives) | installed ✅ (signalp6: 29/29 CPU rc=0; deeplloc2 + deeptmhmm: `--help` verified, weight checks skipped per your call) |
| **manual (1)** | getarea | installed ✅ (env + marker; artifact is yours to place) |
| **test plugins (4)** | **BOLTZ2** (conda, yours), **esmfold** (git), **mmseqs2** (download), **alphafold2** (manual) | scaffolded, **not installed** — your test subjects |

Totals: git 7 / conda 6 / download 5 / manual 2.

## How the install pipeline works now
`pifbif plugins install <name>` reads the `install:` block of `pifbif/plugins/<name>/plugin.yaml` and provisions **best-effort** (never fatal), always writing a marker at `pifbif/plugins/<name>/installed.json` whose `notes` record every step:

- **git** → clone to `plugins/<name>/source/` → best-effort `git lfs pull` → env from `env_file` (plugin dir, then clone) or minimal python env → then `pip install -e` (if pyproject/setup.py), or `pip install <pip_package>`, or an `entry` shim, or a `binary` copy into env `bin/`
- **conda** → `conda create -n <env> -c <channels> <packages>`, or `conda env create -n <env> -f <env_file>` (your BOLTZ2 case)
- **download** → local path/`file://` or fetch into `cache/downloads/<name>/` → extract (zip/tar; `.deb` via dpkg-deb) → `binary` copy / `entry` shim / package-root `pip -e` / `requirements.txt` branch
- **manual** → creates the env, exposes a declared `entry` shim or `binary` from `source/` when present, and records the remaining manual steps in notes

Installed state = marker **or** conda env exists. `plugins new <name>` scaffolds from `pifbif/plugins/TEMPLATE/plugin.template.yaml` (validates lowercase name, refuses duplicates).

## Test suite
`conda run -n pifbif python -m pytest tests/` — **green**. `tests/test_install.py` covers all four flows offline (incl. 4 manual-flow tests); `tests/test_plugin.py` smoke-tests the CLI and now expects all 20 externals. ⚠️ Known quirk: the autouse fixture **deletes live install markers** when pytest runs — installed state survives via the conda-env fallback, so `plugins list` stays correct.

## Open items (on hold, by agreement)
- **Level 2**: per-plugin wrapper CLIs (`plugins/<name>/cli.py`) for the `pifbif run` runner contract
- **P2**: preflight env auto-create · **P4/P7**: FASTQ · **P15**: `pifbif suggest`
- **P9–P12**: structure chain (BOLTZ2 → PPLM → HADDOCK3 → FoldSeek) — your BOLTZ2 scaffold is the start of P9
- Roadmap "Environment notes" still says AMD/ROCm — stale vs. AGENTS.md (L40S + CUDA)

---

# How to test `plugins new` / `plugins install`

All commands from `/home/gamma/projects/PIFBIF`:

## 1. Test `plugins new` (seconds)
```bash
conda run -n pifbif pifbif plugins new mytest
```
Expect: `created .../pifbif/plugins/mytest/plugin.yaml` + next-steps. Then:
```bash
conda run -n pifbif pifbif plugins info mytest     # shows the scaffolded spec
```
Negative paths (each should exit non-zero with a message):
```bash
conda run -n pifbif pifbif plugins new BOLTZ2     # "already exists"
conda run -n pifbif pifbif plugins new BadName    # invalid name
```
Cleanup: `rm -rf pifbif/plugins/mytest`

## 2. Test `plugins install` — one per type, fastest first

**download → `mmseqs2`** (~16 MB, ~1 min):
```bash
conda run -n pifbif pifbif plugins install mmseqs2
conda run -n mmseqs2 mmseqs --version             # should print an MMseqs version
```
What to watch: fetch into `cache/downloads/mmseqs2/`, extract, empty env created, static binary copied into the env's `bin/`.

**conda → `BOLTZ2`** (yours; multi-GB pytorch CUDA env, several minutes):
```bash
conda run -n pifbif pifbif plugins install BOLTZ2
conda run -n BOLTZ2 boltz --help                  # or: boltz predict --help
```
What to watch: it must run `conda env create -n BOLTZ2 -f .../BOLTZ2_CUDA/environment.yaml` (the `env_file` typo fix I made — without it you'd see "env file not found; marker only").

**git → `esmfold`** (clone + env from repo `environment.yml` + `pip install -e`, several minutes):
```bash
conda run -n pifbif pifbif plugins install esmfold
conda run -n esmfold esm-fold --help
```
What to watch: clone into `plugins/esmfold/source/`, LFS no-op, env from the repo's env file, editable install.

**manual → `alphafold2`** (seconds — the rest is yours):
```bash
conda run -n pifbif pifbif plugins install alphafold2
ls /home/gamma/miniconda3/envs/alphafold2/bin/alphafold2   # shim exists
```
Then do the manual part yourself: `git clone https://github.com/deepmind/alphafold pifbif/plugins/alphafold2/source` (+ weights per its README), and `conda run -n alphafold2 alphafold2 --help` should work through the shim.

## 3. Inspect what actually happened
```bash
conda run -n pifbif pifbif plugins                 # installed column
conda run -n pifbif pifbif plugins info mmseqs2    # spec + installed state
cat pifbif/plugins/mmseqs2/installed.json         # marker: every step + notes, incl. failures
```
The marker's `notes` are the ground truth for what ran — best-effort means a failed step shows up there, not as a crash.

## 4. Test `uninstall`
```bash
conda run -n pifbif pifbif plugins uninstall mmseqs2
conda run -n pifbif pifbif plugins info mmseqs2    # installed: no
```

## 5. Finish
```bash
conda run -n pifbif python -m pytest tests/       # green (note: wipes live markers; envs keep state)
```

Suggested order: **1 → mmseqs2 → uninstall → BOLTZ2 → esmfold → alphafold2 → pytest**. That exercises scaffold, all four install flows, uninstall, and the marker/notes trail end-to-end.

One caveat: I'm in Plan mode, so I can't run any of this for you — switch agents when you want me to execute (or just run the commands above yourself; they're all safe, best-effort operations).
