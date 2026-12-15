# Plugin Install / Uninstall

> How `pifbif plugins install` / `uninstall` work, verified end-to-end with the
> **effectorp** plugin (uninstall → purge → reinstall → real run). Findings and
> fixes from that test cycle are in §5.

---

## 1. Installed state

An external plugin is *installed* when **either** of these is true:

* a marker file exists: `plugin_dir/installed.json` (written by `install`), or
* its conda env exists (`conda_env_exists`).

`pifbif plugins list` / `info` report `installed: yes/no` from this check.
In-process plugins are always installed. Note the marker is the *source of
truth for the CLI*, while conda-env creation, git clones and downloads are
best-effort provisioning steps recorded in the marker's `notes`.

## 2. Install (`pifbif plugins install <name>`)

Provisioning is driven entirely by the `install:` block of the plugin's
`plugin.yaml` (`InstallSpec`). Everything is best-effort: a failed step is
recorded in the marker notes, the marker is still written, and the install
still succeeds.

| `type` | What happens |
|---|---|
| `git` | clone `url` into `plugin_dir/source` (existing non-empty clone is kept; LFS objects fetched best-effort) → create the conda env from `env_file` (plugin dir, then clone) or a minimal python env → **install declared `packages` into the env** → install the source: `pip install -e` for a python package, an `entry` shim in the env's `bin/` for a script-based repo, or a `binary` copy |
| `conda` | `conda create -n <env> -c <channels> <packages>` (or from `env_file` when no packages) → if a git `url` is also declared, clone it and install it into the env (the env file carries the runtime stack, the repo carries the tool — e.g. BOLTZ2) |
| `download` | fetch `url` into `cache/downloads/<name>` (local `file://` / plain paths used as-is), extract (`.deb` via `dpkg-deb`, `__MACOSX` skipped) → copy `binary` into the env, or move a source distribution into `plugin_dir/source` and drop an `entry` shim / `pip install -e` / `pip install -r requirements.txt` |
| `manual` | user provisions the artifact (e.g. into `plugin_dir/source`); the env is created and a declared `entry` shim or `binary` is exposed |

Universal extras (all install types):

* **`packages` / `channels`** — honoured in every env-creation path, not just
  `conda`. After the env exists (created or pre-existing), declared packages
  are installed via `conda install -n <env> -c <channels> <packages>`
  (idempotent no-op when already present).
* **`setup`** — a shell command run in `plugin_dir/source` *after*
  provisioning, under the plugin's conda env when it exists
  (`conda run -n <env> sh -c <setup>`), else with the system `sh`. Use it for
  post-provisioning steps such as unpacking a bundled archive.

The marker (`plugin_dir/installed.json`) records name, version, env, install
type, url, timestamp and the full provisioning notes.

## 3. Uninstall (`pifbif plugins uninstall <name> [--purge]`)

Uninstall removes **everything that makes `installed` true**:

| | marker | conda env | clone (`plugin_dir/source`) | downloads (`cache/downloads/<name>`) | `plugin.yaml` |
|---|---|---|---|---|---|
| plain uninstall | removed | removed | kept | kept | **never touched** |
| `--purge` | removed | removed | removed | removed | **never touched** |

* Plain uninstall leaves the clone and downloads in place, so a reinstall is
  fast (no re-clone / re-download).
* `--purge` also cleans up leftover artifacts even when the plugin is no
  longer "installed" (e.g. a clone left behind after a plain uninstall).
* `plugin.yaml` and the rest of the plugin dir are never touched, so a purged
  plugin can always be reinstalled from its manifest alone.
* Returns `not installed` (rc=1) only when there is genuinely nothing to
  remove (plain: no marker and no env; purge: no marker, env, clone or
  downloads).

## 4. Reinstall

`install` is idempotent: an existing non-empty clone is kept ("clone already
present"), a pre-existing env is reused, and declared `packages` are
re-asserted into it (so an env predating the `packages` declaration gets
fixed on reinstall). The marker is rewritten.

## 5. Findings from the effectorp test cycle (2026-09-29)

effectorp (git-based, script repo with bundled Weka) was the test subject.
Three bugs were found and fixed:

1. **Uninstall refused env-only installs.** `uninstall_plugin` returned
   `not installed` unless the *marker* existed, even though `plugins info`
   reported `installed: yes` via the env. Fixed: installed = marker **or**
   env; plain uninstall removes both.
2. **Purge did nothing on env-only installs** (same root cause). Fixed as
   above; `--purge` now also removes `plugin_dir/source` and
   `cache/downloads/<name>`, and cleans leftovers even when not installed.
3. **Reinstall produced a broken env.** The git flow created only a minimal
   python env: `packages`/`channels` were ignored and nothing ran after the
   clone, so the env had no `java`/`unzip` and the bundled `weka-3-8-4.zip`
   was never unzipped. The real run failed with
   `Path to WEKA software does not exist!` (rc=1). Fixed by making
   `packages`/`channels` universal (shared `_install_packages` helper in
   every env-creation path) and adding the universal `setup` field (run in
   the source root under the env). The effectorp manifest now declares
   `packages: [openjdk, unzip]`, `channels: [conda-forge]` and
   `setup: 'unzip -q -o weka-3-8-4.zip'` — data only, no effectorp-specific
   code.

### Verification (live, `conda run -n pifbif pifbif …`)

* Baseline: `plugins info effectorp` → `installed: yes` (env-only, no marker).
* `uninstall effectorp --purge` → `uninstalled: conda env removed; clone
  removed`; plugin dir left with **only `plugin.yaml`** (untouched, original
  timestamp); `installed: no`. Second `--purge` → `not installed`.
* Reinstall (old code) → minimal env, no java, weka not unzipped; real run
  failed rc=1 (bug 3 documented).
* Reinstall (fixed code) → `conda install -n effectorp -y -c conda-forge
  openjdk unzip` ✓, shim recreated, `conda run -n effectorp sh -c
  'unzip -q -o weka-3-8-4.zip'` ✓, marker written, `installed: yes`.
* End-to-end run: `conda run -n effectorp effectorp -i
  …/source/Effectors.fasta -f` → **rc=0**, 9 proteins classified (7 predicted
  effectors; 4 cytoplasmic, 3 apoplastic) in fungal mode.

## 6. Tests

Offline tests in `tests/test_install.py` (all provisioning faked by the
autouse fixture in `tests/conftest.py`):

* `test_uninstall_removes_marker` — marker-only install state.
* `test_uninstall_purge_removes_clone_and_downloads` — purge removes clone +
  downloads and **leaves `plugin.yaml` in place**.
* `test_uninstall_env_only_removes_env` — env-only state (the effectorp
  case): env removed, `installed` becomes `no`.
* `test_uninstall_not_installed` — nothing to remove → `not installed`.
* `test_uninstall_purge_cleans_leftover_source` — purge cleans a leftover
  clone even when not installed.
* `test_git_flow_packages_and_setup` — git flow installs declared packages
  into the env and runs `setup` under the env (`conda run` branch).
* `test_download_flow_setup_runs_in_source` — `setup` is universal: runs in
  the source root in the download flow too (system `sh` when no env).

Full suite: `pytest tests/` — green (81 passed).
