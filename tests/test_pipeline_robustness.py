"""Pipeline robustness tests (Phase 4, offline).

Covers:

* fail-fast pipeline validation — unknown plugins, missing ``adapter.yaml``
  for external steps, ref structure (forward/self refs, unknown named
  outputs, empty ``record.`` refs, missing ``$var`` values, bad adapter
  input defaults) — all raised as ``PipelineError`` before any step runs;
* record saving on pipeline failure (partial in-process work + provenance
  from earlier steps are kept);
* step aliases (``as:``) — the key for upstream refs, workdirs, artifacts,
  and provenance, so a plugin may appear twice in a pipeline.

Uses the same canned demo plugins as ``test_pipelines.py`` (``demo_a``
predicts, ``demo_b`` refines) plus:

* ``demo_in`` — an in-process plugin that flags the record (registered
  directly in the registry);
* ``demo_c`` — an external plugin with **no** ``adapter.yaml``.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

import pifbif.adapter as adapter_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.pipelines import PipelineError, load_pipeline, run_pipeline
from pifbif.plugins import PluginRegistry
from pifbif.plugins.base import BasePlugin, PluginContext, PluginKind, PluginResult

runner = CliRunner()

SEQ = "MKTAYIAK"
RECORD_ID = "P00533"


# ---------------------------------------------------------------------------
# Canned project (same demo_a/demo_b adapters as test_pipelines.py)
# ---------------------------------------------------------------------------

def _make_project(root: Path) -> None:
    (root / "pipelines").mkdir(parents=True)
    for name, env in (("demo_a", "demo_a_env"), ("demo_b", "demo_b_env")):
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
        if name == "demo_a":
            adapter = {
                "binary": "demo",
                "args": [
                    "--in", "{input_dir}/in.txt",
                    "--out", "{output_dir}",
                    "--workers", "{setting:workers}",
                ],
                "defaults": {"workers": 1},
                "inputs": [
                    {"name": "sequence", "type": "fasta", "dest": "{input_dir}/in.txt"},
                ],
                "outputs": {
                    "auto": True,
                    "named": [{"name": "model", "glob": "{output_dir}/*.cif"}],
                },
            }
        else:
            adapter = {
                "binary": "demo",
                "args": [
                    "--in", "{input_dir}/structure.cif",
                    "--out", "{output_dir}",
                    "--ligand", "{input:ligand}",
                ],
                "inputs": [
                    {"name": "structure", "type": "file", "dest": "{input_dir}/structure.cif"},
                    {"name": "ligand", "type": "value"},
                ],
                "outputs": {
                    "auto": True,
                    "named": [{"name": "refined", "glob": "{output_dir}/*.cif"}],
                },
            }
        (d / "adapter.yaml").write_text(yaml.safe_dump(adapter))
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


class _DemoInProcess(BasePlugin):
    """In-process demo: flags the record (stand-in for a light analysis)."""

    name = "demo_in"
    version = "0.1.0"
    kind = PluginKind.ANALYSIS
    module = "tests.test_pipeline_robustness"

    def run(self, record, ctx: PluginContext) -> PluginResult:
        record.flags["demo_in_ran"] = True
        return PluginResult(status="ok")


def _registry_with_inprocess(cfg: Config) -> PluginRegistry:
    reg = _registry(cfg)
    reg.register(_DemoInProcess())
    return reg


def _write_pipeline(root: Path, name: str, spec: dict) -> None:
    (root / "pipelines" / f"{name}.yaml").write_text(yaml.safe_dump(spec))


# ---------------------------------------------------------------------------
# Faked adapter subprocess
# ---------------------------------------------------------------------------

class _FakeProc:
    def __init__(self, returncode: int = 0, stdout: str = "", stderr: str = ""):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def _install_fake_execute(monkeypatch, cmds: list[list[str]], fail_env: str | None = None) -> None:
    """Replace ``adapter._execute``: write ``<env>.cif`` into ``--out <dir>``."""
    def fake_execute(cmd, env, timeout):
        cmds.append(list(cmd))
        env_name = cmd[cmd.index("-n") + 1]
        out_dir = None
        for i, a in enumerate(cmd):
            if a == "--out":
                out_dir = Path(cmd[i + 1])
        if out_dir is not None:
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / f"{env_name}.cif").write_text(f"structure for {env_name}\n")
        if fail_env is not None and env_name == fail_env:
            return _FakeProc(returncode=1, stderr="boom: simulated failure")
        return _FakeProc()

    monkeypatch.setattr(adapter_mod, "_execute", fake_execute)


def _expect_validation_error(project, monkeypatch, spec, name="p",
                             overrides=None, registry=None) -> None:
    """Write ``spec`` and assert ``run_pipeline`` raises ``PipelineError``
    without launching any subprocess."""
    _write_pipeline(project, name, spec)
    cfg = Config.load()
    rec = _make_record(project)
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)
    with pytest.raises(PipelineError):
        run_pipeline(name, rec, cfg, HttpClient(cfg),
                     registry or _registry(cfg), overrides=overrides or {})
    assert cmds == []  # fail-fast: no step was launched


# ---------------------------------------------------------------------------
# Fail-fast validation (before any step runs)
# ---------------------------------------------------------------------------

def test_fail_fast_unknown_plugin(project, monkeypatch):
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [{"plugin": "ghost"}]},
    )


def test_fail_fast_external_without_adapter(project, monkeypatch):
    d = project / "plugins" / "demo_c"
    d.mkdir(parents=True)
    (d / "plugin.yaml").write_text(yaml.safe_dump({
        "name": "demo_c",
        "version": "0.1.0",
        "kind": "heavy",
        "description": "external plugin without adapter.yaml",
        "conda_env": "demo_c_env",
        "command": "python -m demo_c",
        "default": False,
    }))
    (d / "installed.json").write_text(json.dumps({"installed_at": "2026-09-30T00:00:00Z"}))
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [{"plugin": "demo_c"}]},
    )


def test_fail_fast_forward_ref(project, monkeypatch):
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [
            {"plugin": "demo_a",
             "inputs": {"sequence": "record.sequence.seq"},
             "settings": {"workers": "demo_b.outputs.refined"}},
            {"plugin": "demo_b",
             "inputs": {"structure": "demo_a.outputs.model", "ligand": "$ligand"}},
        ]},
        overrides={"ligand": "1ABC"},
    )


def test_fail_fast_self_ref(project, monkeypatch):
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [
            {"plugin": "demo_a",
             "inputs": {"sequence": "record.sequence.seq"},
             "settings": {"workers": "demo_a.outputs.model"}},
        ]},
    )


def test_fail_fast_unknown_named_output(project, monkeypatch):
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [
            {"plugin": "demo_a", "inputs": {"sequence": "record.sequence.seq"}},
            {"plugin": "demo_b",
             "inputs": {"structure": "demo_a.outputs.nope", "ligand": "$ligand"}},
        ]},
        overrides={"ligand": "1ABC"},
    )


def test_fail_fast_missing_set_var(project, monkeypatch):
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [
            {"plugin": "demo_b",
             "inputs": {"structure": "record.sequence.seq", "ligand": "$missing"}},
        ]},
    )


def test_fail_fast_empty_record_ref(project, monkeypatch):
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [
            {"plugin": "demo_a", "inputs": {"sequence": "record."}},
        ]},
    )


def test_fail_fast_bad_adapter_default_ref(project, monkeypatch):
    """An adapter input default with an unresolvable ref is caught when the
    pipeline does not provide that input."""
    d = project / "plugins" / "demo_a"
    adapter = yaml.safe_load((d / "adapter.yaml").read_text())
    adapter["inputs"][0]["default"] = "$missing"
    (d / "adapter.yaml").write_text(yaml.safe_dump(adapter))
    _expect_validation_error(
        project, monkeypatch,
        {"name": "p", "steps": [{"plugin": "demo_a"}]},
    )


def test_adapter_default_not_checked_when_provided(project, monkeypatch):
    """A bad adapter input default is ignored when the pipeline provides the
    input (the default is never resolved)."""
    d = project / "plugins" / "demo_a"
    adapter = yaml.safe_load((d / "adapter.yaml").read_text())
    adapter["inputs"][0]["default"] = "$missing"
    (d / "adapter.yaml").write_text(yaml.safe_dump(adapter))
    _write_pipeline(project, "p", {"name": "p", "steps": [
        {"plugin": "demo_a", "inputs": {"sequence": "record.sequence.seq"}},
    ]})
    cfg = Config.load()
    rec = _make_record(project)
    _install_fake_execute(monkeypatch, [])
    result = run_pipeline("p", rec, cfg, HttpClient(cfg), _registry(cfg))
    assert result.status == "ok"


# ---------------------------------------------------------------------------
# Structural validation (load_pipeline)
# ---------------------------------------------------------------------------

def test_load_pipeline_duplicate_alias(project):
    _write_pipeline(project, "dup", {"name": "dup", "steps": [
        {"plugin": "demo_a", "as": "x"},
        {"plugin": "demo_b", "as": "x"},
    ]})
    cfg = Config.load()
    with pytest.raises(PipelineError, match="duplicate step alias"):
        load_pipeline("dup", cfg)


def test_load_pipeline_inputs_must_be_mapping(project):
    _write_pipeline(project, "badshape", {"name": "badshape", "steps": [
        {"plugin": "demo_a", "inputs": ["record.sequence.seq"]},
    ]})
    cfg = Config.load()
    with pytest.raises(PipelineError, match="'inputs' must be a mapping"):
        load_pipeline("badshape", cfg)


# ---------------------------------------------------------------------------
# Record saving on pipeline failure
# ---------------------------------------------------------------------------

def test_save_record_on_failure(project, monkeypatch):
    _write_pipeline(project, "p", {"name": "p", "steps": [
        {"plugin": "demo_in"},
        {"plugin": "demo_a", "inputs": {"sequence": "record.sequence.seq"}},
    ]})
    cfg = Config.load()
    rec = _make_record(project)
    _install_fake_execute(monkeypatch, [], fail_env="demo_a_env")
    result = run_pipeline("p", rec, cfg, HttpClient(cfg), _registry_with_inprocess(cfg))
    assert result.status == "error"
    assert result.failed_step == "demo_a"
    assert result.failures_dir is not None
    # record saved with the in-process mutation + provenance from both steps
    saved = ProteinRecord.from_json(
        (project / "cache" / "records" / RECORD_ID / "record.json").read_text()
    )
    assert saved.flags.get("demo_in_ran") is True
    sources = {p.source: p.status for p in saved.provenance}
    assert sources["demo_in"] == "ok"
    assert sources["demo_a"] == "error"


# ---------------------------------------------------------------------------
# Step aliases (as:) — a plugin may appear twice
# ---------------------------------------------------------------------------

def test_alias_duplicate_plugin(project, monkeypatch):
    _write_pipeline(project, "p", {"name": "p", "steps": [
        {"plugin": "demo_a", "as": "a1", "inputs": {"sequence": "record.sequence.seq"}},
        {"plugin": "demo_a", "as": "a2", "inputs": {"sequence": "record.sequence.seq"}},
        {"plugin": "demo_b", "as": "b1",
         "inputs": {"structure": "a2.outputs.model", "ligand": "$ligand"}},
    ]})
    cfg = Config.load()
    rec = _make_record(project)
    _install_fake_execute(monkeypatch, [])
    result = run_pipeline("p", rec, cfg, HttpClient(cfg), _registry(cfg),
                          overrides={"ligand": "1ABC"})
    assert result.status == "ok"
    assert [s.alias for s in result.steps] == ["a1", "a2", "b1"]
    # separate workdirs per alias (same plugin twice)
    for alias in ("a1", "a2"):
        assert (project / "cache" / "work" / RECORD_ID / alias / "io.json").exists()
    # step 3 consumed step 2's output via the alias ref
    b_in = project / "cache" / "work" / RECORD_ID / "b1" / "input" / "structure.cif"
    assert b_in.read_text() == "structure for demo_a_env\n"
    # provenance + artifacts keyed by alias
    saved = ProteinRecord.from_json(
        (project / "cache" / "records" / RECORD_ID / "record.json").read_text()
    )
    sources = {p.source: p.status for p in saved.provenance}
    assert sources == {"a1": "ok", "a2": "ok", "b1": "ok"}
    assert set(saved.artifacts) == {"a1", "a2", "b1"}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def test_cli_pipeline_alias_table(project, monkeypatch):
    _make_record(project)
    _write_pipeline(project, "p", {"name": "p", "steps": [
        {"plugin": "demo_a", "as": "a1", "inputs": {"sequence": "record.sequence.seq"}},
    ]})
    _install_fake_execute(monkeypatch, [])
    result = runner.invoke(app, ["run", "p", RECORD_ID])
    assert result.exit_code == 0, result.output
    assert "a1" in result.output


def test_cli_pipeline_validation_error(project):
    _make_record(project)
    _write_pipeline(project, "p", {"name": "p", "steps": [{"plugin": "ghost"}]})
    result = runner.invoke(app, ["run", "p", RECORD_ID])
    assert result.exit_code == 1
    assert "unknown plugin" in result.output
