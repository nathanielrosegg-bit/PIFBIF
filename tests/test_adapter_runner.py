"""Adapter unification tests (offline).

Phase 3: external execution converges on the single adapter contract.

Covers:

* ``PluginRunner._run_external`` delegates to ``adapter.run_step`` when the
  plugin dir has an ``adapter.yaml`` (and falls back to the legacy
  ``--record/--workdir/--out`` contract otherwise);
* the ``io.json`` payload and ``PluginResult`` carry ``command`` /
  ``duration`` / ``env_fingerprint``;
* provenance entries for adapter steps on both the runner path and the
  pipeline path;
* the real ``boltz2`` and ``haddock3`` ``adapter.yaml`` files load and render
  correctly (faked ``adapter._execute`` + ``env_fingerprint``);
* single-plugin ``pifbif run <plugin> <record> --set k=v`` flows settings and
  input values through the adapter.

Canned project layout (under a temp ``PIFBIF_ROOT``)::

    pipelines/solo.yaml          demo_adapter (single step)
    plugins/demo_adapter/{plugin.yaml,adapter.yaml,installed.json}
    plugins/demo_legacy/{plugin.yaml,installed.json}   (no adapter.yaml)
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

import pifbif.adapter as adapter_mod
import pifbif.cli as cli_mod
import pifbif.runner as runner_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.pipelines import run_pipeline
from pifbif.plugins import PluginRegistry
from pifbif.plugins.base import PluginContext

runner = CliRunner()

SEQ = "MKTAYIAK"
RECORD_ID = "P00533"


# ---------------------------------------------------------------------------
# Canned project
# ---------------------------------------------------------------------------

def _make_project(root: Path) -> None:
    """Create pipelines/ + two external demo plugins under ``root``."""
    (root / "pipelines").mkdir(parents=True)
    (root / "pipelines" / "solo.yaml").write_text(yaml.safe_dump({
        "name": "solo",
        "description": "demo: single adapter step",
        "steps": [
            {
                "plugin": "demo_adapter",
                "inputs": {"sequence": "record.sequence.seq"},
                "settings": {"workers": 2},
            },
        ],
    }))

    for name, env, with_adapter in (
        ("demo_adapter", "demo_adapter_env", True),
        ("demo_legacy", "demo_legacy_env", False),
    ):
        d = root / "plugins" / name
        d.mkdir(parents=True)
        (d / "plugin.yaml").write_text(yaml.safe_dump({
            "name": name,
            "version": "0.1.0",
            "kind": "heavy",
            "description": f"demo plugin {name}",
            "conda_env": env,
            "command": f"python -m {name}",
            "default": False,
        }))
        if with_adapter:
            (d / "adapter.yaml").write_text(yaml.safe_dump({
                "binary": "demo",
                "args": [
                    "--in", "{input_dir}/in.txt",
                    "--out", "{output_dir}",
                    "--workers", "{setting:workers}",
                ],
                "defaults": {"workers": 1},
                "inputs": [
                    {"name": "sequence", "type": "fasta",
                     "default": "record.sequence.seq", "dest": "{input_dir}/in.txt"},
                ],
                "outputs": {
                    "auto": True,
                    "named": [{"name": "model", "glob": "{output_dir}/*.cif"}],
                },
            }))
        # install marker so the is_installed() gate passes
        (d / "installed.json").write_text(json.dumps({"installed_at": "2026-09-30T00:00:00Z"}))


@pytest.fixture
def project(tmp_path, monkeypatch) -> Path:
    """A temp PIFBIF root with the demo plugins, isolated cache/exports."""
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


def _builtin_plugin_dir(name: str) -> Path:
    return Path(__file__).resolve().parent.parent / "pifbif" / "plugins" / name


# ---------------------------------------------------------------------------
# Fakes
# ---------------------------------------------------------------------------

class _FakeProc:
    def __init__(self, returncode: int = 0, stdout: str = "", stderr: str = ""):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def _install_fake_execute(monkeypatch, cmds: list[list[str]],
                          outputs: tuple[tuple[str, str], ...] = (),
                          fail_env: str | None = None) -> None:
    """Replace ``adapter._execute``: record the argv, write ``outputs`` files.

    ``outputs`` is a list of ``(flag, filename)`` pairs: when ``flag`` occurs
    in the argv, ``filename`` is written into the directory that follows it.
    """
    def fake_execute(cmd, env, timeout):
        cmds.append(list(cmd))
        env_name = cmd[cmd.index("-n") + 1]
        for flag, filename in outputs:
            if flag in cmd:
                dest = Path(cmd[cmd.index(flag) + 1]) / filename
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_text(f"artifact for {env_name}\n")
        if fail_env is not None and env_name == fail_env:
            return _FakeProc(returncode=1, stderr="boom: simulated failure")
        return _FakeProc()

    monkeypatch.setattr(adapter_mod, "_execute", fake_execute)


def _install_fake_execute_haddock3(monkeypatch, cmds: list[list[str]]) -> None:
    """Replace ``adapter._execute`` for the haddock3 wrapper argv.

    The wrapper argv is positional (no ``--out`` flag): the last three
    elements are the (empty) ``restraints`` / ``reference`` /
    ``restraints_tbl`` value inputs, so ``<output_dir>`` is ``cmd[-4]``.
    The real wrapper writes its ranked models under
    ``<output_dir>/haddock3_run/<module>/cluster_*_model_*.pdb``, so the fake
    does the same to satisfy the adapter's named-output glob.
    """
    def fake_execute(cmd, env, timeout):
        cmds.append(list(cmd))
        env_name = cmd[cmd.index("-n") + 1]
        out_dir = Path(cmd[-4])  # output_dir precedes the 3 value inputs
        model_dir = out_dir / "haddock3_run" / "seletopclusts"
        model_dir.mkdir(parents=True, exist_ok=True)
        (model_dir / "cluster_1_model_1.pdb").write_text(f"artifact for {env_name}\n")
        return _FakeProc()

    monkeypatch.setattr(adapter_mod, "_execute", fake_execute)


def _install_fake_subprocess(monkeypatch, cmds: list[list[str]]) -> None:
    """Replace ``subprocess.run`` (legacy runner path): write result.json."""
    def fake_run(cmd, capture_output=True, text=True, timeout=None, env=None):
        cmds.append(list(cmd))
        for i, a in enumerate(cmd):
            if a == "--out":
                out_path = Path(cmd[i + 1])
                out_path.parent.mkdir(parents=True, exist_ok=True)
                out_path.write_text(json.dumps(
                    {"status": "ok", "data": {"x": 1}, "artifacts": ["a.cif"]}
                ))
        return _FakeProc()

    monkeypatch.setattr(runner_mod.subprocess, "run", fake_run)


# ---------------------------------------------------------------------------
# Runner: adapter delegation vs legacy fallback
# ---------------------------------------------------------------------------

def test_run_external_delegates_to_adapter(project, monkeypatch):
    """adapter.yaml present -> adapter.run_step drives the run."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("demo_adapter")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds, outputs=[("--out", "demo_adapter_env.cif")])
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)

    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, settings={"workers": 3})
    result = runner_mod.PluginRunner(cfg, HttpClient(cfg)).run(plugin, rec, ctx)

    assert result.status == "ok"
    # adapter argv was built (not the legacy --record/--workdir/--out contract)
    assert cmds and cmds[0][:5] == ["conda", "run", "--no-capture-output", "-n", "demo_adapter_env"]
    assert "--record" not in cmds[0] and "--workdir" not in cmds[0]
    # ctx.settings flowed through the adapter
    assert cmds[0][cmds[0].index("--workers") + 1] == "3"
    # PluginResult carries the provenance fields
    assert result.command == " ".join(cmds[0])
    assert result.env_fingerprint == "fake:demo_adapter_env"
    assert result.duration >= 0
    # provenance entry recorded on the record
    entry = rec.provenance[-1]
    assert entry.source == "demo_adapter"
    assert entry.status == "ok"
    assert entry.command == result.command
    assert entry.env_fingerprint == "fake:demo_adapter_env"
    assert entry.duration == round(result.duration, 3)
    # io.json payload carries the same fields
    io = json.loads(
        (project / "cache" / "work" / RECORD_ID / "demo_adapter" / "io.json").read_text()
    )
    assert io["command"] == result.command
    assert io["duration"] == result.duration
    assert io["env_fingerprint"] == result.env_fingerprint


def test_run_external_legacy_fallback(project, monkeypatch):
    """No adapter.yaml -> legacy --record/--workdir/--out contract."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("demo_legacy")
    cmds: list[list[str]] = []
    _install_fake_subprocess(monkeypatch, cmds)
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)

    ctx = PluginContext(cfg, HttpClient(cfg), record=rec)
    result = runner_mod.PluginRunner(cfg, HttpClient(cfg)).run(plugin, rec, ctx)

    assert result.status == "ok"
    assert result.data == {"x": 1}
    assert result.artifacts == ["a.cif"]
    cmd = cmds[0]
    assert cmd[cmd.index("--record") + 1].endswith("record.json")
    assert cmd[cmd.index("--workdir") + 1].endswith("demo_legacy")
    assert cmd[cmd.index("--out") + 1].endswith("result.json")
    # legacy path: no exact command in the result; provenance falls back to
    # the manifest command + a live env fingerprint
    assert result.command is None
    entry = rec.provenance[-1]
    assert entry.command == "conda run -n demo_legacy_env python -m demo_legacy"
    assert entry.env_fingerprint == "fake:demo_legacy_env"


def test_run_external_adapter_failure(project, monkeypatch):
    """A failing adapter run surfaces status/error + quarantines files."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("demo_adapter")
    _install_fake_execute(
        monkeypatch, [], outputs=[("--out", "demo_adapter_env.cif")],
        fail_env="demo_adapter_env",
    )
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)

    ctx = PluginContext(cfg, HttpClient(cfg), record=rec)
    result = runner_mod.PluginRunner(cfg, HttpClient(cfg)).run(plugin, rec, ctx)

    assert result.status == "error"
    assert result.error is not None and "exit 1" in result.error
    assert result.command is not None  # exact command still recorded
    entry = rec.provenance[-1]
    assert entry.status == "error"
    assert entry.command == result.command
    assert entry.env_fingerprint == "fake:demo_adapter_env"
    # generated file quarantined out of the workdir
    workdir = project / "cache" / "work" / RECORD_ID / "demo_adapter"
    assert not (workdir / "output" / "demo_adapter_env.cif").exists()
    io = json.loads((workdir / "io.json").read_text())
    assert io["status"] == "error"
    assert io["failures_dir"] is not None
    assert Path(io["failures_dir"]).exists()


# ---------------------------------------------------------------------------
# run_step io payload
# ---------------------------------------------------------------------------

def test_run_step_io_payload_has_provenance_fields(project, monkeypatch):
    """run_step returns command/duration/env_fingerprint in the io payload."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("demo_adapter")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds, outputs=[("--out", "demo_adapter_env.cif")])

    io = adapter_mod.run_step(
        plugin, rec, cfg,
        cfg.cache_dir / "work" / RECORD_ID / "demo_adapter",
        inputs={"sequence": SEQ},
    )
    assert io["status"] == "ok"
    assert io["command"].startswith("conda run --no-capture-output -n demo_adapter_env")
    assert isinstance(io["duration"], float) and io["duration"] >= 0
    assert io["env_fingerprint"] == "fake:demo_adapter_env"
    # named output captured
    assert io["outputs"]["model"].endswith("demo_adapter_env.cif")


# ---------------------------------------------------------------------------
# Pipeline path: adapter provenance
# ---------------------------------------------------------------------------

def test_pipeline_adapter_step_records_provenance(project, monkeypatch):
    """run_pipeline records a ProvenanceEntry (command + fingerprint) per adapter step."""
    cfg = Config.load()
    rec = _make_record(project)
    _install_fake_execute(monkeypatch, [], outputs=[("--out", "demo_adapter_env.cif")])

    result = run_pipeline("solo", rec, cfg, HttpClient(cfg), _registry(cfg))
    assert result.status == "ok"
    entry = rec.provenance[-1]
    assert entry.source == "demo_adapter"
    assert entry.status == "ok"
    assert entry.command is not None
    assert entry.command.startswith("conda run --no-capture-output -n demo_adapter_env")
    assert entry.env_fingerprint == "fake:demo_adapter_env"
    assert entry.duration is not None


# ---------------------------------------------------------------------------
# CLI: single-plugin run through the adapter
# ---------------------------------------------------------------------------

def test_cli_run_single_plugin_adapter(project, monkeypatch):
    """pifbif run <plugin> <record> --set k=v flows through the adapter."""
    _make_record(project)
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds, outputs=[("--out", "demo_adapter_env.cif")])
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)

    result = runner.invoke(app, ["run", "demo_adapter", RECORD_ID, "--set", "workers=5"])
    assert result.exit_code == 0, result.output
    assert "demo_adapter: ok" in result.output
    # --set beat the adapter default (1) in the built argv
    assert cmds and cmds[0][cmds[0].index("--workers") + 1] == "5"
    # the saved record carries the adapter provenance
    saved = ProteinRecord.from_json(
        (project / "cache" / "records" / RECORD_ID / "record.json").read_text()
    )
    entry = saved.provenance[-1]
    assert entry.source == "demo_adapter"
    assert entry.command is not None
    assert entry.env_fingerprint == "fake:demo_adapter_env"


def test_cli_run_single_plugin_haddock3_with_set_inputs(project, monkeypatch):
    """pifbif run haddock3 <record> --set receptor=... --set ligand=... works.

    The real built-in haddock3 plugin (adapter.yaml) receives its required
    file inputs as ``--set`` values.
    """
    _make_record(project)
    cfg = Config.load()
    rec_dir = cfg.cache_dir / "records" / RECORD_ID
    receptor = rec_dir / "receptor.cif"
    ligand = rec_dir / "ligand.cif"
    receptor.write_text("RECEPTOR\n")
    ligand.write_text("LIGAND\n")
    cmds: list[list[str]] = []
    _install_fake_execute_haddock3(monkeypatch, cmds)
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)
    monkeypatch.setattr(cli_mod, "is_installed", lambda p, config=None: True)

    result = runner.invoke(
        app, ["run", "haddock3", RECORD_ID,
              "--set", f"receptor={receptor}", "--set", f"ligand={ligand}"]
    )
    assert result.exit_code == 0, result.output
    assert "haddock3: ok" in result.output
    cmd = cmds[0]
    workdir = cfg.cache_dir / "work" / RECORD_ID / "haddock3"
    # wrapper argv: python <workdir>/haddock3_wrapper.py <receptor> <ligand> <output_dir>
    assert cmd[:5] == ["conda", "run", "--no-capture-output", "-n", "haddock3"]
    assert cmd[5] == "python"
    assert cmd[6] == str(workdir / "haddock3_wrapper.py")
    assert cmd[7] == str(workdir / "input" / "receptor.pdb")
    assert cmd[8] == str(workdir / "input" / "ligand.pdb")
    assert cmd[9] == str(workdir / "output")
    # wrapper rendered + inputs materialized
    assert (workdir / "haddock3_wrapper.py").exists()
    assert (workdir / "input" / "receptor.pdb").read_text() == "RECEPTOR\n"


# ---------------------------------------------------------------------------
# Real boltz2 + haddock3 adapter.yaml
# ---------------------------------------------------------------------------

def test_boltz2_adapter_config():
    cfg = adapter_mod.load_adapter_config(_builtin_plugin_dir("boltz2"))
    assert cfg is not None
    assert cfg.binary == "boltz"
    # verified boltz flags: --devices is an INTEGER count; the accelerator TYPE
    # is --accelerator; --output_format pdb so haddock3 can consume the model.
    assert cfg.defaults == {
        "accelerator": "gpu", "devices": 1, "recycling_steps": 3,
        "output_format": "pdb", "timeout": 3600,
    }
    assert [i.name for i in cfg.inputs] == ["sequence"]
    # ``value`` type: not materialized to a file; the template renders the raw
    # sequence string (boltz's parse_fasta rejects the adapter's FASTA header).
    assert cfg.inputs[0].type == "value"
    assert cfg.inputs[0].default == "record.sequence.seq"
    assert [r.template for r in cfg.renders] == ["templates/protein.yaml.tmpl"]
    assert [n.name for n in cfg.outputs_named] == ["predicted_structure"]
    assert cfg.outputs_named[0].glob == "{output_dir}/**/*_model_0.pdb"
    assert adapter_mod.declared_settings(
        cfg, _builtin_plugin_dir("boltz2")
    ) == {"accelerator", "devices", "recycling_steps", "output_format", "timeout"}


def test_haddock3_adapter_config():
    cfg = adapter_mod.load_adapter_config(_builtin_plugin_dir("haddock3"))
    assert cfg is not None
    # The real HADDOCK3 CLI is ``haddock3 <workflow_file>`` (no -i/-l/-o), so
    # the adapter drives a rendered wrapper script with the env's ``python``.
    assert cfg.binary == "python"
    # HADDOCK3 2026.8.0 standard-protocol values (verified from defaults.yaml).
    assert cfg.defaults == {
        "ncores": 4, "sampling": 1000, "nemsteps": 200,
        "kncs": 1.0, "seed": 1,
        "top_clusters": 1000, "top_models": 10,
        "contact_prob_cutoff": 0.5, "max_restraints": 20,
        "timeout": 14400,
    }
    assert [(i.name, i.type) for i in cfg.inputs] == [
        ("receptor", "pdb"), ("ligand", "pdb"), ("restraints", "value"),
        ("reference", "value"), ("restraints_tbl", "value"),
    ]
    assert [r.template for r in cfg.renders] == ["templates/haddock3_wrapper.py.tmpl"]
    assert [n.name for n in cfg.outputs_named] == ["ranked_structures"]
    assert cfg.outputs_named[0].glob == "{output_dir}/**/cluster_*_model_*.pdb"


def test_boltz2_adapter_run_end_to_end(project, monkeypatch):
    """The real boltz2 adapter.yaml renders its template and captures outputs."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("boltz2")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds, outputs=[("--out_dir", "boltz2_model_0.pdb")])

    workdir = cfg.cache_dir / "work" / RECORD_ID / "boltz2"
    io = adapter_mod.run_step(plugin, rec, cfg, workdir)

    assert io["status"] == "ok"
    cmd = cmds[0]
    assert cmd[:5] == ["conda", "run", "--no-capture-output", "-n", "boltz2"]
    assert cmd[5] == "boltz" and cmd[6] == "predict"
    # defaults applied (no settings given)
    assert cmd[cmd.index("--accelerator") + 1] == "gpu"
    assert cmd[cmd.index("--devices") + 1] == "1"
    assert cmd[cmd.index("--recycling_steps") + 1] == "3"
    assert cmd[cmd.index("--output_format") + 1] == "pdb"
    # the sequence input is a ``value`` (not materialized to a file); the
    # template renders the raw sequence string
    input_dir = workdir / "input"
    assert not (input_dir / "seq.fasta").exists()
    rendered = (input_dir / "protein.yaml").read_text()
    assert f"record {RECORD_ID}" in rendered
    assert f'sequence: "{SEQ}"' in rendered
    assert "protein:" in rendered
    # named output captured (top model is a .pdb)
    assert io["outputs"]["predicted_structure"] == str(workdir / "output" / "boltz2_model_0.pdb")
    assert io["env_fingerprint"] == "fake:boltz2"


def test_boltz2_adapter_settings_override(project, monkeypatch):
    """--set values flow through the real boltz2 adapter argv."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("boltz2")
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds, outputs=[("--out_dir", "boltz2_model_0.pdb")])

    io = adapter_mod.run_step(
        plugin, rec, cfg,
        cfg.cache_dir / "work" / RECORD_ID / "boltz2",
        overrides={"accelerator": "cpu", "recycling_steps": 5},
    )
    cmd = cmds[0]
    assert cmd[cmd.index("--accelerator") + 1] == "cpu"
    assert cmd[cmd.index("--recycling_steps") + 1] == "5"
    # overridden values beat the defaults; untouched defaults pass through
    assert io["settings"] == {
        "accelerator": "cpu", "devices": 1, "recycling_steps": 5,
        "output_format": "pdb", "timeout": 3600,
    }


# ---------------------------------------------------------------------------
# Per-stage timeout (5.2)
# ---------------------------------------------------------------------------

def _install_fake_execute_capture_timeout(monkeypatch) -> list:
    """Replace ``adapter._execute``: record ``(cmd, timeout)`` pairs."""
    calls: list[tuple[list[str], float | None]] = []
    def fake_execute(cmd, env, timeout):
        calls.append((list(cmd), timeout))
        return _FakeProc()
    monkeypatch.setattr(adapter_mod, "_execute", fake_execute)
    return calls


def test_stage_timeout_from_adapter_default(project, monkeypatch):
    """The adapter's ``timeout`` default bounds the subprocess (5.2)."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("boltz2")
    calls = _install_fake_execute_capture_timeout(monkeypatch)
    adapter_mod.run_step(
        plugin, rec, cfg, cfg.cache_dir / "work" / RECORD_ID / "boltz2")
    assert calls[0][1] == 3600.0


def test_stage_timeout_override_beats_default_and_env(project, monkeypatch):
    """--set timeout=... wins over the adapter default and the env var."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("boltz2")
    monkeypatch.setenv(adapter_mod.PLUGIN_TIMEOUT_ENV, "999")
    calls = _install_fake_execute_capture_timeout(monkeypatch)
    adapter_mod.run_step(
        plugin, rec, cfg,
        cfg.cache_dir / "work" / RECORD_ID / "boltz2",
        overrides={"timeout": "1234"},
    )
    assert calls[0][1] == 1234.0


def test_env_timeout_fallback_when_setting_zero(project, monkeypatch):
    """No adapter timeout default -> the global env var is the fallback."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("demo_adapter")  # defaults: {"workers": 1}
    monkeypatch.setenv(adapter_mod.PLUGIN_TIMEOUT_ENV, "999")
    calls = _install_fake_execute_capture_timeout(monkeypatch)
    adapter_mod.run_step(
        plugin, rec, cfg, cfg.cache_dir / "work" / RECORD_ID / "demo")
    assert calls[0][1] == 999.0


def test_no_timeout_when_neither_set(project, monkeypatch):
    """No adapter default and no env var -> timeout stays None (no ceiling)."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("demo_adapter")
    monkeypatch.delenv(adapter_mod.PLUGIN_TIMEOUT_ENV, raising=False)
    calls = _install_fake_execute_capture_timeout(monkeypatch)
    adapter_mod.run_step(
        plugin, rec, cfg, cfg.cache_dir / "work" / RECORD_ID / "demo")
    assert calls[0][1] is None


def test_resolve_settings_coerces_string_overrides():
    """--set values (strings) are coerced to the adapter default's type (2.5)."""
    from pifbif.adapter import AdapterConfig, resolve_settings

    cfg = AdapterConfig(
        binary="test",
        defaults={"n": 1, "f": 0.5, "b": True, "s": "x", "g": "0"},
    )
    resolved = resolve_settings(
        cfg, {}, {},
        {"n": "3", "f": "0.25", "b": "false", "s": "y", "g": "1"},
    )
    assert resolved["n"] == 3 and isinstance(resolved["n"], int)
    assert resolved["f"] == 0.25 and isinstance(resolved["f"], float)
    assert resolved["b"] is False
    # str defaults stay strings (g is a gpu id: "0"/"auto"/index-as-string)
    assert resolved["s"] == "y" and isinstance(resolved["s"], str)
    assert resolved["g"] == "1" and isinstance(resolved["g"], str)
    # non-string values pass through unchanged
    resolved2 = resolve_settings(cfg, {"n": 7}, {}, {})
    assert resolved2["n"] == 7 and isinstance(resolved2["n"], int)
    # unparseable string falls back to the original string
    resolved3 = resolve_settings(cfg, {}, {}, {"n": "abc"})
    assert resolved3["n"] == "abc"


def test_haddock3_adapter_run_end_to_end(project, monkeypatch):
    """The real haddock3 adapter.yaml consumes file inputs and captures outputs."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("haddock3")
    cmds: list[list[str]] = []
    _install_fake_execute_haddock3(monkeypatch, cmds)

    rec_dir = cfg.cache_dir / "records" / RECORD_ID
    rec_dir.mkdir(parents=True, exist_ok=True)
    receptor = rec_dir / "receptor.cif"
    ligand = rec_dir / "ligand.cif"
    receptor.write_text("RECEPTOR\n")
    ligand.write_text("LIGAND\n")

    workdir = cfg.cache_dir / "work" / RECORD_ID / "haddock3"
    io = adapter_mod.run_step(
        plugin, rec, cfg, workdir,
        inputs={"receptor": str(receptor), "ligand": str(ligand)},
    )

    assert io["status"] == "ok"
    cmd = cmds[0]
    assert cmd[:5] == ["conda", "run", "--no-capture-output", "-n", "haddock3"]
    assert cmd[5] == "python"
    # wrapper argv: python <workdir>/haddock3_wrapper.py <receptor> <ligand> <output_dir>
    assert cmd[6] == str(workdir / "haddock3_wrapper.py")
    # inputs materialized into the workdir and referenced in the argv
    assert cmd[7] == str(workdir / "input" / "receptor.pdb")
    assert cmd[8] == str(workdir / "input" / "ligand.pdb")
    assert cmd[9] == str(workdir / "output")
    # wrapper rendered + materialized copies exist
    assert (workdir / "haddock3_wrapper.py").exists()
    assert (workdir / "input" / "receptor.pdb").read_text() == "RECEPTOR\n"
    # named output captured (ranked models from the seletopclusts module)
    assert io["outputs"]["ranked_structures"] == str(
        workdir / "output" / "haddock3_run" / "seletopclusts" / "cluster_1_model_1.pdb"
    )
    assert io["env_fingerprint"] == "fake:haddock3"


def test_boltz2_adapter_failure_quarantines(project, monkeypatch):
    """A failing boltz2 run quarantines its generated files."""
    cfg = Config.load()
    rec = _make_record(project)
    plugin = _registry(cfg).get("boltz2")
    _install_fake_execute(
        monkeypatch, [], outputs=[("--out_dir", "boltz2_model_0.cif")], fail_env="boltz2"
    )

    workdir = cfg.cache_dir / "work" / RECORD_ID / "boltz2"
    io = adapter_mod.run_step(plugin, rec, cfg, workdir)

    assert io["status"] == "error"
    assert io["error"] is not None and "exit 1" in io["error"]
    assert io["failures_dir"] is not None
    fail_dir = Path(io["failures_dir"])
    assert fail_dir.exists()
    assert (fail_dir / "output" / "boltz2_model_0.cif").exists()
    assert not (workdir / "output" / "boltz2_model_0.cif").exists()


# ---------------------------------------------------------------------------
# resolve_ref (unit)
# ---------------------------------------------------------------------------

def test_resolve_ref_record_path():
    record_data = {"sequence": {"seq": "MKTAYIAK"}}
    assert adapter_mod.resolve_ref("record.sequence.seq", record_data) == "MKTAYIAK"


def test_resolve_ref_record_list_index():
    record_data = {"accessions": {"pdb": ["1ABC", "2DEF"]}}
    assert adapter_mod.resolve_ref("record.accessions.pdb[0]", record_data) == "1ABC"
    assert adapter_mod.resolve_ref("record.accessions.pdb[1]", record_data) == "2DEF"


def test_resolve_ref_record_missing_field():
    record_data = {"sequence": {"seq": "MKTAYIAK"}}
    with pytest.raises(adapter_mod.AdapterError, match="no field"):
        adapter_mod.resolve_ref("record.missing.path", record_data)


def test_resolve_ref_record_bad_index():
    record_data = {"accessions": {"pdb": ["1ABC"]}}
    with pytest.raises(adapter_mod.AdapterError, match="bad list index"):
        adapter_mod.resolve_ref("record.accessions.pdb[5]", record_data)


def test_resolve_ref_upstream_output():
    upstream = {"boltz2": {"outputs": {"predicted_structure": "/tmp/x.cif"}, "status": "ok"}}
    assert adapter_mod.resolve_ref(
        "boltz2.outputs.predicted_structure", {}, upstream
    ) == "/tmp/x.cif"


def test_resolve_ref_upstream_missing_step():
    with pytest.raises(adapter_mod.AdapterError, match="unknown upstream step"):
        adapter_mod.resolve_ref("ghost.outputs.model", {}, {})


def test_resolve_ref_upstream_missing_output():
    upstream = {"boltz2": {"outputs": {}, "status": "ok"}}
    with pytest.raises(adapter_mod.AdapterError, match="no output"):
        adapter_mod.resolve_ref("boltz2.outputs.model", {}, upstream)


def test_resolve_ref_var():
    assert adapter_mod.resolve_ref("$ligand", {}, {}, {"ligand": "1ABC"}) == "1ABC"


def test_resolve_ref_var_missing():
    with pytest.raises(adapter_mod.AdapterError, match="missing --set value"):
        adapter_mod.resolve_ref("$ligand", {}, {}, {})


def test_resolve_ref_literal_and_non_string():
    assert adapter_mod.resolve_ref("literal", {}, {}, {}) == "literal"
    assert adapter_mod.resolve_ref(42, {}, {}, {}) == 42
    assert adapter_mod.resolve_ref(None, {}, {}, {}) is None
