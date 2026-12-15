"""Settings model tests (offline).

Covers the per-plugin settings stack:

* the user settings file ``PIFBIF_ROOT/.pifbif.yaml`` (``Config.user_settings``
  / ``Config.user_plugin_settings``),
* the adapter precedence ``--set`` > pipeline step > user file >
  ``adapter.yaml defaults``,
* unknown-setting warnings (warn, never fail),
* in-process pipeline steps receiving merged settings via ``ctx.settings``.

Canned project layout (under a temp ``PIFBIF_ROOT``)::

    pipelines/solo.yaml    demo_a (step settings: workers=2)
    plugins/demo_a/{plugin.yaml,adapter.yaml,installed.json}

``demo_a``'s adapter declares ``defaults: {workers: 1, seed: 1}`` and an
argv template using ``{setting:workers}`` / ``{setting:seed}``; the fake
``adapter._execute`` records the built argv so tests can assert which
settings value won.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

import pifbif.adapter as adapter_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.pipelines import run_pipeline
from pifbif.plugins import PluginRegistry
from pifbif.plugins.base import BasePlugin, PluginKind, PluginResult

runner = CliRunner()

SEQ = "MKTAYIAK"
RECORD_ID = "P00533"


# ---------------------------------------------------------------------------
# Canned project
# ---------------------------------------------------------------------------

def _make_project(root: Path) -> None:
    """Create pipelines/ + one external demo plugin under ``root``."""
    (root / "pipelines").mkdir(parents=True)
    (root / "pipelines" / "solo.yaml").write_text(yaml.safe_dump({
        "name": "solo",
        "description": "demo: single step",
        "steps": [
            {
                "plugin": "demo_a",
                "inputs": {"sequence": "record.sequence.seq"},
                "settings": {"workers": 2},
            },
        ],
    }))

    d = root / "plugins" / "demo_a"
    d.mkdir(parents=True)
    (d / "plugin.yaml").write_text(yaml.safe_dump({
        "name": "demo_a",
        "version": "0.1.0",
        "kind": "heavy",
        "description": "demo plugin demo_a",
        "conda_env": "demo_a_env",
        "command": "python -m demo_a",
        "default": False,
    }))
    (d / "adapter.yaml").write_text(yaml.safe_dump({
        "binary": "demo",
        "args": [
            "--in", "{input_dir}/in.txt",
            "--out", "{output_dir}",
            "--workers", "{setting:workers}",
            "--seed", "{setting:seed}",
        ],
        "defaults": {"workers": 1, "seed": 1},
        "inputs": [
            {"name": "sequence", "type": "fasta", "dest": "{input_dir}/in.txt"},
        ],
        "outputs": {
            "auto": True,
            "named": [{"name": "model", "glob": "{output_dir}/*.cif"}],
        },
    }))
    (d / "installed.json").write_text(json.dumps({"installed_at": "2026-09-30T00:00:00Z"}))


@pytest.fixture
def project(tmp_path, monkeypatch) -> Path:
    """A temp PIFBIF root with the canned pipeline + demo plugin."""
    root = tmp_path / "proj"
    _make_project(root)
    monkeypatch.setenv("PIFBIF_ROOT", str(root))
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(root / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(root / "exports"))
    return root


def _make_record(root: Path, record_id: str = RECORD_ID) -> ProteinRecord:
    rec = ProteinRecord(record_id=record_id, query=Query(type="accession", value=record_id))
    rec.set_sequence(SEQ, "file")
    d = root / "cache" / "records" / record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    return rec


def _registry(cfg: Config) -> PluginRegistry:
    reg = PluginRegistry()
    reg.discover(cfg)
    return reg


def _write_user_settings(root: Path, plugins: dict) -> None:
    (root / ".pifbif.yaml").write_text(yaml.safe_dump({"plugins": plugins}))


# ---------------------------------------------------------------------------
# Faked adapter subprocess
# ---------------------------------------------------------------------------

class _FakeProc:
    def __init__(self, returncode: int = 0, stdout: str = "", stderr: str = ""):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def _install_fake_execute(monkeypatch, cmds: list[list[str]]) -> None:
    """Replace ``adapter._execute``: record the argv, write ``<env>.cif``."""
    def fake_execute(cmd, env, timeout):
        cmds.append(list(cmd))
        env_name = cmd[cmd.index("-n") + 1]
        for i, a in enumerate(cmd):
            if a == "--out":
                out_dir = Path(cmd[i + 1])
                out_dir.mkdir(parents=True, exist_ok=True)
                (out_dir / f"{env_name}.cif").write_text(f"structure for {env_name}\n")
        return _FakeProc()

    monkeypatch.setattr(adapter_mod, "_execute", fake_execute)


def argv_value(cmd: list[str], flag: str) -> str:
    return cmd[cmd.index(flag) + 1]


def _workdir(project: Path, plugin: str = "demo_a") -> Path:
    return project / "cache" / "work" / RECORD_ID / plugin


# ---------------------------------------------------------------------------
# Config: user settings file
# ---------------------------------------------------------------------------

def test_user_settings_absent(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    cfg = Config.load()
    assert cfg.user_settings == {}
    assert cfg.user_plugin_settings("boltz2") == {}
    assert cfg.user_settings_path == tmp_path / ".pifbif.yaml"


def test_user_settings_loaded(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    (tmp_path / ".pifbif.yaml").write_text(yaml.safe_dump({
        "plugins": {"boltz2": {"devices": "cuda", "recycling_steps": 3}},
    }))
    cfg = Config.load()
    assert cfg.user_plugin_settings("boltz2") == {"devices": "cuda", "recycling_steps": 3}
    assert cfg.user_plugin_settings("haddock3") == {}


def test_user_settings_invalid_yaml(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    (tmp_path / ".pifbif.yaml").write_text("plugins: [unclosed")
    cfg = Config.load()
    assert cfg.user_settings == {}
    assert cfg.user_plugin_settings("boltz2") == {}


def test_user_settings_not_mapping(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    (tmp_path / ".pifbif.yaml").write_text("- just\n- a\n- list\n")
    cfg = Config.load()
    assert cfg.user_settings == {}


def test_user_settings_bad_plugin_shape(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    (tmp_path / ".pifbif.yaml").write_text(yaml.safe_dump({"plugins": {"boltz2": "oops"}}))
    cfg = Config.load()
    assert cfg.user_plugin_settings("boltz2") == {}


# ---------------------------------------------------------------------------
# Per-machine conda env override
# ---------------------------------------------------------------------------

def test_conda_env_override_resolved_at_construction(tmp_path, monkeypatch):
    """plugins.<name>.conda_env in .pifbif.yaml overrides the manifest env."""
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    (tmp_path / ".pifbif.yaml").write_text(yaml.safe_dump({
        "plugins": {"boltz2": {"conda_env": "boltz_rocm7"}},
    }))
    cfg = Config.load()
    reg = PluginRegistry()
    reg.discover(cfg)
    assert reg.get("boltz2").conda_env == "boltz_rocm7"


def test_conda_env_override_absent_uses_manifest(tmp_path, monkeypatch):
    """No override -> the manifest's canonical env applies."""
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    cfg = Config.load()
    reg = PluginRegistry()
    reg.discover(cfg)
    assert reg.get("boltz2").conda_env == "boltz2"
    assert reg.get("haddock3").conda_env == "haddock3"


def test_user_plugin_settings_excludes_conda_env(tmp_path, monkeypatch):
    """conda_env is reserved: it never leaks into the adapter settings stack."""
    monkeypatch.setenv("PIFBIF_ROOT", str(tmp_path))
    (tmp_path / ".pifbif.yaml").write_text(yaml.safe_dump({
        "plugins": {"boltz2": {"conda_env": "boltz_rocm7", "devices": "cpu"}},
    }))
    cfg = Config.load()
    assert cfg.user_plugin_settings("boltz2") == {"devices": "cpu"}
    assert cfg.conda_env_override("boltz2") == "boltz_rocm7"
    assert cfg.conda_env_override("haddock3") is None


# ---------------------------------------------------------------------------
# adapter.run_step: precedence
# ---------------------------------------------------------------------------

def test_run_step_precedence_overrides_step_user_defaults(project, monkeypatch):
    """--set > step settings > user file > adapter defaults."""
    cfg = Config.load()
    rec = _make_record(project)
    _write_user_settings(project, {"demo_a": {"workers": 8, "seed": 5}})
    plugin = _registry(cfg).get("demo_a")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)

    adapter_mod.run_step(
        plugin, rec, cfg, _workdir(project),
        inputs={"sequence": SEQ},
        settings={"workers": 2},
        user_settings=cfg.user_plugin_settings("demo_a"),
        overrides={"seed": 42},
    )
    # step (2) beats user (8) and default (1)
    assert argv_value(cmds[0], "--workers") == "2"
    # --set (42) beats user (5) and default (1)
    assert argv_value(cmds[0], "--seed") == "42"


def test_run_step_user_beats_default(project, monkeypatch):
    """User file sits above adapter defaults."""
    cfg = Config.load()
    rec = _make_record(project)
    _write_user_settings(project, {"demo_a": {"workers": 8}})
    plugin = _registry(cfg).get("demo_a")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)

    adapter_mod.run_step(
        plugin, rec, cfg, _workdir(project),
        inputs={"sequence": SEQ},
        user_settings=cfg.user_plugin_settings("demo_a"),
    )
    assert argv_value(cmds[0], "--workers") == "8"
    assert argv_value(cmds[0], "--seed") == "1"  # untouched default


def test_run_step_extra_setting_passes_through(project, monkeypatch):
    """A setting not in defaults/templates is passed through (and warned)."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("demo_a")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)

    io = adapter_mod.run_step(
        plugin, rec, cfg, _workdir(project),
        inputs={"sequence": SEQ},
        settings={"extra_flag": "on"},
    )
    assert io["settings"]["extra_flag"] == "on"
    # declared settings still resolved
    assert io["settings"]["workers"] == 1
    assert io["settings"]["seed"] == 1


def test_run_step_unknown_setting_warns(project, monkeypatch, caplog):
    """Unknown keys from any layer warn (and never fail the run)."""
    cfg = Config.load()
    rec = _make_record(project)
    _write_user_settings(project, {"demo_a": {"user_bogus": 1}})
    plugin = _registry(cfg).get("demo_a")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)

    with caplog.at_level(logging.WARNING, logger="pifbif.adapter"):
        io = adapter_mod.run_step(
            plugin, rec, cfg, _workdir(project),
            inputs={"sequence": SEQ},
            settings={"step_bogus": 2},
            user_settings=cfg.user_plugin_settings("demo_a"),
            overrides={"set_bogus": 3},
        )
    assert io["status"] == "ok"
    messages = "\n".join(caplog.messages)
    assert "'user_bogus'" in messages and "user file" in messages
    assert "'step_bogus'" in messages and "pipeline step" in messages
    assert "'set_bogus'" in messages and "--set" in messages


# ---------------------------------------------------------------------------
# run_pipeline: settings flow
# ---------------------------------------------------------------------------

def test_run_pipeline_passes_user_settings(project, monkeypatch):
    """User file feeds the adapter step (below step settings, above defaults)."""
    cfg = Config.load()
    rec = _make_record(project)
    _write_user_settings(project, {"demo_a": {"seed": 7}})
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)

    result = run_pipeline("solo", rec, cfg, HttpClient(cfg), _registry(cfg))
    assert result.status == "ok"
    # step setting (workers=2) from the pipeline yaml beats the default
    assert argv_value(cmds[0], "--workers") == "2"
    # user file seed=7 beats the default (1)
    assert argv_value(cmds[0], "--seed") == "7"


def test_run_pipeline_cli_override_beats_user_file(project, monkeypatch):
    """--set beats the user file even when the step declares nothing."""
    cfg = Config.load()
    rec = _make_record(project)
    _write_user_settings(project, {"demo_a": {"seed": 7}})
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)

    result = run_pipeline(
        "solo", rec, cfg, HttpClient(cfg), _registry(cfg), overrides={"seed": 99}
    )
    assert result.status == "ok"
    assert argv_value(cmds[0], "--seed") == "99"


class _SettingsProbe(BasePlugin):
    """In-process plugin that records the settings it was given."""

    name = "probe"
    version = "0.1.0"
    kind = PluginKind.ANALYSIS

    def __init__(self) -> None:
        self.seen_settings: dict | None = None

    def run(self, record, ctx):
        self.seen_settings = dict(ctx.settings)
        return PluginResult(status="ok")


def test_inprocess_step_receives_merged_settings(project, monkeypatch):
    """In-process steps get --set > step > user merged into ctx.settings."""
    cfg = Config.load()
    rec = _make_record(project)
    probe = _SettingsProbe()
    reg = PluginRegistry()
    reg.register(probe)
    (project / "pipelines" / "probe.yaml").write_text(yaml.safe_dump({
        "name": "probe",
        "steps": [{"plugin": "probe", "settings": {"foo": "step"}}],
    }))
    _write_user_settings(project, {"probe": {"foo": "user", "bar": "user"}})

    result = run_pipeline("probe", rec, cfg, HttpClient(cfg), reg, overrides={"foo": "cli"})
    assert result.status == "ok"
    assert probe.seen_settings == {"foo": "cli", "bar": "user"}


def test_cli_run_pipeline_user_settings_end_to_end(project, monkeypatch):
    """CLI: user file + --set combine through the pipeline run."""
    _make_record(project)
    _write_user_settings(project, {"demo_a": {"seed": 7}})
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)

    result = runner.invoke(app, ["run", "solo", RECORD_ID, "--set", "workers=4"])
    assert result.exit_code == 0, result.output
    # --set workers=4 beats the step setting (2); user seed=7 beats the default
    assert argv_value(cmds[0], "--workers") == "4"
    assert argv_value(cmds[0], "--seed") == "7"
