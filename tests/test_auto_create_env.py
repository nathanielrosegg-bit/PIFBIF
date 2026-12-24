"""Run-time conda env auto-create (P2): config resolution, the runner
preflight hook, the CLI flag, and the gather no-provisioning policy.

Offline like the rest of the suite: ``install_mod._run`` never shells out
(shared conftest fake, or a local recorder here), ``conda_env_exists`` is
faked, and the GPU/disk probes are patched where determinism matters (the
dev box may be ROCm, CI NVIDIA — neither should decide test outcomes).
"""

from __future__ import annotations

import logging
import time
from pathlib import Path

# isolated_dirs is a pytest fixture (imported for availability, not used as a
# value) — noqa so ruff's F401 doesn't strip the import.
from test_plugin import _mock_uniprot_anchor, isolated_dirs, runner  # noqa: F401

import pifbif.plugins.install as install_mod
import pifbif.runner as runner_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.plugins import ExternalPlugin
from pifbif.plugins.base import (
    InstallSpec,
    PluginContext,
    PluginKind,
    PluginManifest,
    PluginRequirements,
)
from pifbif.runner import PluginRunner, ensure_run_env, invalidate_env_cache


def make_plugin(tmp_path: Path, name: str, install: InstallSpec | None = None,
                **manifest_kw) -> ExternalPlugin:
    """A real ExternalPlugin with a Python-built manifest (no YAML)."""
    plugin_dir = tmp_path / "plugins" / name
    plugin_dir.mkdir(parents=True, exist_ok=True)
    manifest = PluginManifest(
        name=name,
        version="1.0.0",
        kind=PluginKind.ANALYSIS,
        description=f"test plugin {name}",
        conda_env=name,
        command=name,
        default=False,
        install=install,
        **manifest_kw,
    )
    return ExternalPlugin(manifest, plugin_dir)


def record_install_run(monkeypatch, ok: bool = True) -> list[list[str]]:
    """Replace ``install_mod._run`` with a recorder; return the command log."""
    cmds: list[list[str]] = []

    def fake_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        cmds.append(list(cmd))
        notes.append("running: " + " ".join(cmd))
        return ok

    monkeypatch.setattr(install_mod, "_run", fake_run)
    return cmds


def make_ctx(config: Config) -> PluginContext:
    rec = ProteinRecord(record_id="R001", query=Query(type="accession", value="P001"))
    return PluginContext(config, HttpClient(config), record=rec)


def write_settings(root: Path, text: str) -> None:
    (root / ".pifbif.yaml").write_text(text)


# ---------------------------------------------------------------------------
# Config resolution: per-plugin > top-level > default (on)
# ---------------------------------------------------------------------------

def test_config_auto_create_envs_default(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    cfg = Config.load()
    assert cfg.auto_create_envs() is True
    assert cfg.auto_create_envs("anything") is True


def test_config_auto_create_envs_global_and_per_plugin(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    write_settings(tmp_path, "auto_create_envs: false\n")
    cfg = Config.load()
    assert cfg.auto_create_envs() is False
    assert cfg.auto_create_envs("boltz2") is False
    # per-plugin wins over the global setting
    write_settings(
        tmp_path,
        "auto_create_envs: false\nplugins:\n  haddock3:\n    auto_create_envs: true\n",
    )
    cfg = Config.load()
    assert cfg.auto_create_envs("haddock3") is True
    assert cfg.auto_create_envs("boltz2") is False
    # non-boolean values are ignored -> default on (quoted: YAML would parse
    # a bare `yes` as True)
    write_settings(tmp_path, "auto_create_envs: 'yes'\n")
    cfg = Config.load()
    assert cfg.auto_create_envs() is True


# ---------------------------------------------------------------------------
# PluginRunner.preflight hook
# ---------------------------------------------------------------------------

def test_preflight_auto_creates_missing_env(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(
        tmp_path, "autoenv_a",
        InstallSpec(type="conda", packages=["pkg"], channels=["bioconda"]),
    )
    reason = PluginRunner(cfg, HttpClient(cfg)).preflight(plugin, make_ctx(cfg))
    assert reason is None
    assert ["conda", "create", "-n", "autoenv_a", "-c", "bioconda", "pkg"] in cmds


def test_preflight_env_present_skips_provisioning(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(tmp_path, "autoenv_b", InstallSpec(type="conda"))
    assert PluginRunner(cfg, HttpClient(cfg)).preflight(plugin, make_ctx(cfg)) is None
    assert cmds == []


def test_preflight_disabled_by_config(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    write_settings(tmp_path, "auto_create_envs: false\n")
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(tmp_path, "autoenv_c", InstallSpec(type="conda"))
    reason = PluginRunner(cfg, HttpClient(cfg)).preflight(plugin, make_ctx(cfg))
    assert reason == "conda env 'autoenv_c' not found"
    assert cmds == []


def test_preflight_runner_flag_overrides_config(tmp_path, isolated_dirs, monkeypatch):
    """runner.auto_create_env (the CLI flag) beats the config, both ways."""
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    write_settings(tmp_path, "auto_create_envs: false\n")
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(tmp_path, "autoenv_d", InstallSpec(type="conda"))
    r = PluginRunner(cfg, HttpClient(cfg), auto_create_env=True)
    assert r.preflight(plugin, make_ctx(cfg)) is None
    assert any(c[:2] == ["conda", "create"] for c in cmds)

    cmds.clear()
    write_settings(tmp_path, "auto_create_envs: true\n")
    cfg2 = Config.load()
    r2 = PluginRunner(cfg2, HttpClient(cfg2), auto_create_env=False)
    assert r2.preflight(plugin, make_ctx(cfg2)) == "conda env 'autoenv_d' not found"
    assert cmds == []


def test_preflight_gpu_gate_runs_before_provisioning(tmp_path, isolated_dirs, monkeypatch):
    """Never provision an env on a machine that cannot run the tool."""
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    monkeypatch.setattr(
        runner_mod, "gpu_available", lambda vendor=None: (False, "no NVIDIA GPU")
    )
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(
        tmp_path, "autoenv_gpu", InstallSpec(type="conda"),
        requires_gpu=True, requires=PluginRequirements(gpu="nvidia"),
    )
    reason = PluginRunner(cfg, HttpClient(cfg)).preflight(plugin, make_ctx(cfg))
    assert reason == "GPU unavailable (no NVIDIA GPU)"
    assert cmds == []


def test_preflight_disk_gate_runs_before_provisioning(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(
        tmp_path, "autoenv_disk", InstallSpec(type="conda"), min_storage_gb=1e9,
    )
    reason = PluginRunner(cfg, HttpClient(cfg)).preflight(plugin, make_ctx(cfg))
    assert reason is not None and reason.startswith("insufficient disk")
    assert cmds == []


def test_preflight_auto_create_failure_surfaces_reason(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    record_install_run(monkeypatch, ok=False)
    cfg = Config.load()
    plugin = make_plugin(
        tmp_path, "autoenv_fail", InstallSpec(type="conda", packages=["pkg"]),
    )
    reason = PluginRunner(cfg, HttpClient(cfg)).preflight(plugin, make_ctx(cfg))
    assert reason is not None
    assert "auto-create failed" in reason
    assert "conda env create failed" in reason


def test_preflight_git_spec_points_at_install_cli(tmp_path, isolated_dirs, monkeypatch):
    """Env-only scope: source-provisioning specs defer to `plugins install`."""
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(
        tmp_path, "autoenv_git",
        InstallSpec(type="git", url="https://example.com/g.git"),
    )
    reason = PluginRunner(cfg, HttpClient(cfg)).preflight(plugin, make_ctx(cfg))
    assert "pifbif plugins install autoenv_git" in reason
    assert cmds == []  # nothing provisioned


# ---------------------------------------------------------------------------
# ensure_run_env unit + env cache invalidation
# ---------------------------------------------------------------------------

def test_ensure_run_env_unit_default_on(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(tmp_path, "eu_a", InstallSpec(type="conda"))
    reason = ensure_run_env(plugin, "eu_a", cfg, logging.getLogger("test"))
    assert reason is None
    assert any(c[:2] == ["conda", "create"] for c in cmds)


def test_ensure_run_env_unit_env_exists(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path / "root"))
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)
    cmds = record_install_run(monkeypatch)
    cfg = Config.load()
    plugin = make_plugin(tmp_path, "eu_b", InstallSpec(type="conda"))
    assert ensure_run_env(plugin, "eu_b", cfg, logging.getLogger("test")) is None
    assert cmds == []


def test_invalidate_env_cache():
    runner_mod._ENV_EXISTS_CACHE["cached_env"] = (True, time.time())
    invalidate_env_cache("cached_env")
    assert "cached_env" not in runner_mod._ENV_EXISTS_CACHE
    runner_mod._ENV_EXISTS_CACHE["other"] = (False, time.time())
    invalidate_env_cache()
    assert runner_mod._ENV_EXISTS_CACHE == {}


# ---------------------------------------------------------------------------
# gather policy: bulk annotation never provisions envs mid-run
# ---------------------------------------------------------------------------

def test_gather_never_provisions_envs(isolated_dirs, monkeypatch):
    """Heavy predictors in `gather` keep the skip-and-record behaviour:
    auto-create is forced off regardless of config (provision explicitly
    with `pifbif plugins install` or a single `pifbif run`)."""
    calls: list[bool | None] = []

    def fake_ensure(plugin, env, config, log_, auto_create=None):
        calls.append(auto_create)
        return f"conda env '{env}' not found"

    monkeypatch.setattr(runner_mod, "ensure_run_env", fake_ensure)
    monkeypatch.setattr(runner_mod, "free_disk_gb", lambda p: 1e6)
    _mock_uniprot_anchor(monkeypatch)
    res = runner.invoke(
        app, ["gather", "P00533", "--plugins", "uniprot", "--plugins", "haddock3"]
    )
    assert res.exit_code == 0, res.output
    assert calls, "ensure_run_env was never consulted (haddock3 not run?)"
    assert all(c is False for c in calls)
