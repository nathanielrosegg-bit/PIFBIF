"""env_fingerprint / conda_env_exists caching tests (offline).

The suite-wide autouse fixture (conftest ``_offline_install_state``) replaces
these functions with fakes; each test restores the real implementation
(captured at import time, before the fixture runs) and patches
``subprocess.run`` instead.
"""

from __future__ import annotations

import time
from pathlib import Path

import pifbif.adapter as adapter_mod
import pifbif.runner as runner_mod

# Captured at import time — before the autouse offline fixture replaces them.
_REAL_ENV_FINGERPRINT = adapter_mod.env_fingerprint
_REAL_CONDA_ENV_EXISTS = runner_mod.conda_env_exists


class _FakeProc:
    def __init__(self, stdout: str):
        self.stdout = stdout
        self.returncode = 0


def test_env_fingerprint_cached(monkeypatch):
    adapter_mod._ENV_FINGERPRINT_CACHE.clear()
    monkeypatch.setattr(adapter_mod, "env_fingerprint", _REAL_ENV_FINGERPRINT)
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        return _FakeProc("pkg 1.0 py\n")

    monkeypatch.setattr(adapter_mod.subprocess, "run", fake_run)
    fp1 = adapter_mod.env_fingerprint("testenv")
    fp2 = adapter_mod.env_fingerprint("testenv")
    assert fp1 == fp2
    assert len(calls) == 1  # second call served from cache
    adapter_mod._ENV_FINGERPRINT_CACHE.clear()


def test_env_fingerprint_ttl_expiry(monkeypatch):
    adapter_mod._ENV_FINGERPRINT_CACHE.clear()
    monkeypatch.setattr(adapter_mod, "env_fingerprint", _REAL_ENV_FINGERPRINT)
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        return _FakeProc("pkg 1.0 py\n")

    monkeypatch.setattr(adapter_mod.subprocess, "run", fake_run)
    adapter_mod.env_fingerprint("testenv")
    # age the cache entry beyond the TTL
    adapter_mod._ENV_FINGERPRINT_CACHE["testenv"] = (
        "deadbeef0000", time.monotonic() - adapter_mod._ENV_FINGERPRINT_TTL - 1)
    fp = adapter_mod.env_fingerprint("testenv")
    assert fp != "deadbeef0000"
    assert len(calls) == 2
    adapter_mod._ENV_FINGERPRINT_CACHE.clear()


def test_env_fingerprint_failure_not_cached(monkeypatch):
    adapter_mod._ENV_FINGERPRINT_CACHE.clear()
    monkeypatch.setattr(adapter_mod, "env_fingerprint", _REAL_ENV_FINGERPRINT)

    def fake_run(cmd, **kw):
        raise FileNotFoundError("conda not found")

    monkeypatch.setattr(adapter_mod.subprocess, "run", fake_run)
    assert adapter_mod.env_fingerprint("testenv") == "unknown:testenv"
    assert "testenv" not in adapter_mod._ENV_FINGERPRINT_CACHE


def test_conda_env_exists_cached(monkeypatch):
    runner_mod._ENV_EXISTS_CACHE.clear()
    monkeypatch.setattr(runner_mod, "conda_env_exists", _REAL_CONDA_ENV_EXISTS)
    calls: list[list[str]] = []

    def fake_run(cmd, **kw):
        calls.append(cmd)
        return _FakeProc("# conda environments:\ntestenv  /x/envs/testenv\n")

    monkeypatch.setattr(runner_mod.subprocess, "run", fake_run)
    assert runner_mod.conda_env_exists("testenv") is True
    assert runner_mod.conda_env_exists("testenv") is True
    assert len(calls) == 1  # one conda call total (the old code made two)
    runner_mod._ENV_EXISTS_CACHE.clear()


def test_conda_env_exists_miniforge3_fallback(monkeypatch, tmp_path):
    """With no conda binary, the fallback checks miniforge3 envs too."""
    runner_mod._ENV_EXISTS_CACHE.clear()
    monkeypatch.setattr(runner_mod, "conda_env_exists", _REAL_CONDA_ENV_EXISTS)
    home = tmp_path / "home"
    (home / "miniforge3" / "envs" / "myenv").mkdir(parents=True)

    def fake_run(cmd, **kw):
        raise FileNotFoundError("conda not found")

    monkeypatch.setattr(runner_mod.subprocess, "run", fake_run)
    monkeypatch.setattr(Path, "home", staticmethod(lambda: home))
    assert runner_mod.conda_env_exists("myenv") is True
    runner_mod._ENV_EXISTS_CACHE.clear()
