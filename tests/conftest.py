"""Shared test fixtures: keep the whole suite offline and self-cleaning.

The install module (``pifbif/plugins/install.py``) provisions real git
clones, conda envs and downloads. In tests all of that is faked out:

* every test starts with no install markers present — leftover markers are
  removed first (taxonkit stays installed on purpose after the live
  end-to-end test, so the suite must not assume a clean repo state);
* ``conda_env_exists`` always reports "absent" (no ``conda env list``
  probes, in both ``install`` and ``runner``);
* ``install_mod._run`` never shells out (records the command, returns
  True) — tests that need a failing command re-patch it;
* ``install_mod.urllib.request.urlretrieve`` writes an empty file instead
  of hitting the network;
* ``install_mod.conda_env_path`` resolves to nothing (no env path lookups);
* ``msa_precompute.precompute`` pretends every sequence is already cached
  (no HHblits subprocesses) — tests that exercise the precompute wiring
  patch their own recorder on top of this stub.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import pifbif.adapter as adapter_mod
import pifbif.msa_precompute as msa_precompute_mod
import pifbif.plugins.install as install_mod
import pifbif.runner as runner_mod

_PLUGINS_ROOT = Path(__file__).resolve().parent.parent / "pifbif" / "plugins"


def _external_plugin_dirs() -> list[Path]:
    """Every built-in plugin dir holding a plugin.yaml (TEMPLATE is ignored)."""
    return sorted(d for d in _PLUGINS_ROOT.iterdir() if (d / "plugin.yaml").exists())


@pytest.fixture(autouse=True)
def _offline_install_state(monkeypatch):
    """Self-cleaning, offline install state for every test in the suite."""
    # 1. start from a clean slate: no install markers anywhere
    for d in _external_plugin_dirs():
        marker = d / "installed.json"
        if marker.exists():
            marker.unlink()

    # 2. no conda probes (install + runner) and no `conda list` fingerprinting
    monkeypatch.setattr(install_mod, "conda_env_exists", lambda env: False)
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: False)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: None)
    monkeypatch.setattr(adapter_mod, "env_fingerprint", lambda env: f"fake:{env}")

    # 3. no subprocess: record the command, pretend it succeeded
    def fake_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        notes.append("running: " + " ".join(cmd))
        return True

    monkeypatch.setattr(install_mod, "_run", fake_run)

    # 4. no network: pretend the download landed (empty file)
    def fake_urlretrieve(url, dest):
        Path(dest).write_bytes(b"")
        return str(dest), None

    monkeypatch.setattr(install_mod.urllib.request, "urlretrieve", fake_urlretrieve)

    # 5. no HHblits: the MSA precompute pass (1.5) pretends every sequence
    #    is already cached, so no search subprocess ever starts.
    def fake_precompute(cache_root, sequences, db_prefix, hhblits,
                        n_cpu=8, parallel=4, timeout=3600.0, max_cores=16):
        return {label: "cached" for label in sequences}

    monkeypatch.setattr(msa_precompute_mod, "precompute", fake_precompute)
