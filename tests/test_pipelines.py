"""Pipeline runner tests (offline).

Covers the pipeline engine (``pifbif/pipelines.py``) and its CLI wiring
(``pifbif run <pipeline>`` / ``pifbif pipelines``) using a canned pipeline
definition and a faked adapter subprocess (``adapter._execute``), so no
conda envs, GPUs, or network are involved.

Canned project layout (under a temp ``PIFBIF_ROOT``)::

    pipelines/pipeline1.yaml   demo_a -> demo_b (upstream ref + $var input)
    pipelines/bad.yaml         single step referencing an unknown plugin
    plugins/demo_a/{plugin.yaml,adapter.yaml,installed.json}
    plugins/demo_b/{plugin.yaml,adapter.yaml,installed.json}

``demo_a`` predicts a structure (named output ``model``); ``demo_b``
refines it (consumes ``demo_a.outputs.model`` plus a ``$ligand`` ``--set``
value). The fake ``_execute`` writes ``<env>.cif`` into the step's
``{output_dir}``, standing in for the real tool.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

import pifbif.adapter as adapter_mod
import pifbif.pipelines as pipelines_mod
import pifbif.plugins.install as install_mod
import pifbif.runner as runner_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.locks import RunLock, RunLockError
from pifbif.models import ProteinRecord, Query
from pifbif.pipelines import (
    PipelineError,
    list_pipelines,
    load_pipeline,
    run_batch_pipeline,
    run_pipeline,
)
from pifbif.plugins import PluginRegistry
from pifbif.plugins.base import BasePlugin, PluginResult

runner = CliRunner()

SEQ = "MKTAYIAK"
RECORD_ID = "P00533"


# ---------------------------------------------------------------------------
# Canned project
# ---------------------------------------------------------------------------

def _make_project(root: Path) -> None:
    """Create pipelines/ + two external demo plugins under ``root``."""
    (root / "pipelines").mkdir(parents=True)
    (root / "pipelines" / "pipeline1.yaml").write_text(yaml.safe_dump({
        "name": "pipeline1",
        "description": "demo: predict then refine",
        "steps": [
            {
                "plugin": "demo_a",
                "inputs": {"sequence": "record.sequence.seq"},
                "settings": {"workers": 2},
            },
            {
                "plugin": "demo_b",
                "inputs": {
                    "structure": "demo_a.outputs.model",
                    "ligand": "$ligand",
                },
            },
        ],
    }))
    (root / "pipelines" / "bad.yaml").write_text(yaml.safe_dump({
        "name": "bad",
        "steps": [{"plugin": "ghost"}],
    }))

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
        # install marker so run_pipeline's is_installed() gate passes
        (d / "installed.json").write_text(json.dumps({"installed_at": "2026-09-30T00:00:00Z"}))


@pytest.fixture
def project(tmp_path, monkeypatch) -> Path:
    """A temp PIFBIF root with the canned pipeline + demo plugins, isolated cache/exports."""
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


# ---------------------------------------------------------------------------
# Faked adapter subprocess
# ---------------------------------------------------------------------------

class _FakeProc:
    def __init__(self, returncode: int = 0, stdout: str = "", stderr: str = ""):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


def _install_fake_execute(monkeypatch, cmds: list[list[str]], fail_env: str | None = None) -> None:
    """Replace ``adapter._execute``: write ``<env>.cif`` into ``--out <dir>``.

    With ``fail_env`` that env's run exits 1 (simulating a tool failure).
    """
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


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def test_list_pipelines(project):
    cfg = Config.load()
    assert list_pipelines(cfg) == ["bad", "pipeline1"]


def test_load_pipeline_missing(project):
    cfg = Config.load()
    with pytest.raises(PipelineError):
        load_pipeline("nope", cfg)


# ---------------------------------------------------------------------------
# run_pipeline (engine)
# ---------------------------------------------------------------------------

def test_run_pipeline_ok(project, monkeypatch):
    cfg = Config.load()
    rec = _make_record(project)
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)
    result = run_pipeline(
        "pipeline1", rec, cfg, HttpClient(cfg), _registry(cfg),
        overrides={"ligand": "1ABC"},
    )
    assert result.status == "ok"
    assert [s.plugin for s in result.steps] == ["demo_a", "demo_b"]
    assert all(s.status == "ok" for s in result.steps)
    # pipeline step setting (workers=2) beat the adapter default (1)
    assert "2" in cmds[0]
    # upstream ref: step 2 consumed step 1's named output file
    b_in = project / "cache" / "work" / RECORD_ID / "demo_b" / "input" / "structure.cif"
    assert b_in.exists()
    assert b_in.read_text() == "structure for demo_a_env\n"
    # $var override reached step 2's inputs
    io_b = json.loads((project / "cache" / "work" / RECORD_ID / "demo_b" / "io.json").read_text())
    assert io_b["inputs"]["ligand"] == "1ABC"
    # record saved with artifacts from both steps
    saved = ProteinRecord.from_json(
        (project / "cache" / "records" / RECORD_ID / "record.json").read_text()
    )
    assert saved.artifacts["demo_a"]
    assert saved.artifacts["demo_b"]
    # summary + artifact copies exported
    assert (project / "exports" / RECORD_ID / "pipeline1" / "summary.md").exists()


def test_run_pipeline_failure_quarantines(project, monkeypatch):
    cfg = Config.load()
    rec = _make_record(project)
    _install_fake_execute(monkeypatch, [], fail_env="demo_a_env")
    result = run_pipeline(
        "pipeline1", rec, cfg, HttpClient(cfg), _registry(cfg),
        overrides={"ligand": "1ABC"},
    )
    assert result.status == "error"
    assert result.failed_step == "demo_a"
    assert result.failures_dir is not None
    assert result.failures_dir.exists()
    workdir = project / "cache" / "work" / RECORD_ID / "demo_a"
    # generated files moved out of the workdir
    assert not (workdir / "output" / "demo_a_env.cif").exists()
    assert (result.failures_dir / "output" / "demo_a_env.cif").exists()
    # io.json payload carries the same failures_dir
    io = json.loads((workdir / "io.json").read_text())
    assert io["status"] == "error"
    assert Path(io["failures_dir"]) == result.failures_dir


def test_run_pipeline_unknown_plugin_fails_fast(project, monkeypatch):
    """Unknown plugin names are caught before any step runs (Phase 4)."""
    cfg = Config.load()
    rec = _make_record(project)
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)
    with pytest.raises(PipelineError, match="unknown plugin 'ghost'"):
        run_pipeline("bad", rec, cfg, HttpClient(cfg), _registry(cfg))
    assert cmds == []  # no step was launched


# ---------------------------------------------------------------------------
# CLI: pifbif run <pipeline>
# ---------------------------------------------------------------------------

def test_cli_run_pipeline_ok(project, monkeypatch):
    _make_record(project)
    _install_fake_execute(monkeypatch, [])
    result = runner.invoke(app, ["run", "pipeline1", RECORD_ID, "--set", "ligand=1ABC"])
    assert result.exit_code == 0, result.output
    assert "pipeline pipeline1: ok" in result.output
    assert "demo_a" in result.output
    assert "demo_b" in result.output


def test_cli_run_pipeline_set_override(project, monkeypatch):
    _make_record(project)
    cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, cmds)
    result = runner.invoke(
        app, ["run", "pipeline1", RECORD_ID, "--set", "ligand=1ABC", "--set", "seed=42"]
    )
    assert result.exit_code == 0, result.output
    # --set seed=42 beat the adapter default (1) in the built argv
    assert "42" in cmds[0]


def test_cli_run_pipeline_failure_exit_code(project, monkeypatch):
    _make_record(project)
    _install_fake_execute(monkeypatch, [], fail_env="demo_a_env")
    result = runner.invoke(app, ["run", "pipeline1", RECORD_ID, "--set", "ligand=1ABC"])
    assert result.exit_code == 1
    assert "failed at step: demo_a" in result.output
    assert "quarantined" in result.output


def test_cli_run_pipeline_requires_record(project):
    result = runner.invoke(app, ["run", "pipeline1"])
    assert result.exit_code == 1
    # pipeline branch (batch-aware) message
    assert "record or batch id required" in result.output


def test_cli_run_bad_set_value(project):
    _make_record(project)
    result = runner.invoke(app, ["run", "pipeline1", RECORD_ID, "--set", "noequals"])
    assert result.exit_code == 1
    assert "bad --set value" in result.output


def test_cli_run_unknown_name_still_fails(project):
    result = runner.invoke(app, ["run", "nope"])
    assert result.exit_code == 1
    assert "unknown plugin or chain" in result.output


# ---------------------------------------------------------------------------
# CLI: pifbif pipelines
# ---------------------------------------------------------------------------

def test_cli_pipelines_list(project):
    result = runner.invoke(app, ["pipelines"])
    assert result.exit_code == 0
    assert "pipeline1: demo_a -> demo_b" in result.output
    assert "demo: predict then refine" in result.output
    assert "bad: ghost" in result.output


# ---------------------------------------------------------------------------
# Real pipeline1 (boltz2 -> haddock3) — built-in plugins, offline
# ---------------------------------------------------------------------------

def _make_real_pipeline(root: Path) -> None:
    """Write the real pipeline1.yaml (boltz2 -> haddock3) under ``root``.

    boltz2 and haddock3 are built-in plugins (discovered from
    ``pifbif/plugins/``), so no plugin dirs are created here.
    """
    (root / "pipelines").mkdir(parents=True)
    # Mirrors the real pipelines/pipeline1.yaml: steps + inputs only; the
    # scientific settings come from each adapter.yaml's defaults for free.
    (root / "pipelines" / "pipeline1.yaml").write_text(yaml.safe_dump({
        "name": "pipeline1",
        "description": "BOLTZ2 monomer -> HADDOCK3 refinement",
        "steps": [
            {
                "plugin": "boltz2",
                "inputs": {"sequence": "record.sequence.seq"},
            },
            {
                "plugin": "haddock3",
                "inputs": {
                    "receptor": "boltz2.outputs.predicted_structure",
                    "ligand": "record.accessions.pdb[0]",
                },
            },
        ],
    }))


@pytest.fixture
def real_project(tmp_path, monkeypatch) -> Path:
    """A temp PIFBIF root with the real pipeline1, isolated cache/exports."""
    root = tmp_path / "proj"
    _make_real_pipeline(root)
    monkeypatch.setenv("PIFBIF_ROOT", str(root))
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(root / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(root / "exports"))
    return root


def _make_real_record(root: Path, record_id: str = RECORD_ID) -> ProteinRecord:
    rec = ProteinRecord(record_id=record_id, query=Query(type="accession", value=record_id))
    rec.set_sequence(SEQ, "file")
    rec.accessions.pdb = ["1ABC"]
    d = root / "cache" / "records" / record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    return rec


def _install_fake_execute_real(monkeypatch, cmds: list[list[str]]) -> None:
    """Replace ``adapter._execute``: write step-specific outputs.

    boltz2 (binary ``boltz``) -> ``{output_dir}/protein_model_0.pdb``
    (the ``--out_dir`` flag's directory). haddock3 (binary ``python`` wrapper,
    positional argv) -> ``{output_dir}/haddock3_run/seletopclusts/
    cluster_1_model_1.pdb`` where ``{output_dir}`` is ``cmd[-4]`` (the last
    three argv elements are the empty restraints/reference/restraints_tbl
    value inputs).
    """
    def fake_execute(cmd, env, timeout):
        cmds.append(list(cmd))
        binary = cmd[cmd.index("-n") + 2]
        if binary == "boltz":
            out_dir = Path(cmd[cmd.index("--out_dir") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "protein_model_0.pdb").write_text("boltz structure\n")
        elif binary == "python":
            out_dir = Path(cmd[-4])  # output_dir precedes the 3 value inputs
            model_dir = out_dir / "haddock3_run" / "seletopclusts"
            model_dir.mkdir(parents=True, exist_ok=True)
            (model_dir / "cluster_1_model_1.pdb").write_text("haddock3 ranked\n")
        return _FakeProc()

    monkeypatch.setattr(adapter_mod, "_execute", fake_execute)


def _fake_urlretrieve(monkeypatch) -> None:
    """Fake the RCSB PDB fetch so the pipeline runs offline."""
    def fake(url, dest):
        dest = Path(dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text("LIGAND PDB\n")
    monkeypatch.setattr(adapter_mod, "_urlretrieve", fake)


def test_run_real_pipeline1_ok(real_project, monkeypatch):
    """The real pipeline1 (boltz2 -> haddock3) runs end-to-end offline."""
    cfg = Config.load()
    rec = _make_real_record(real_project)
    cmds: list[list[str]] = []
    _install_fake_execute_real(monkeypatch, cmds)
    _fake_urlretrieve(monkeypatch)
    monkeypatch.setattr(pipelines_mod, "is_installed", lambda p, config=None: True)
    # fully provisioned machine: the envs exist (boltz2 is conda+git-url, so
    # env-only auto-create would refuse it — this test simulates a real install)
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)

    result = run_pipeline("pipeline1", rec, cfg, HttpClient(cfg), _registry(cfg))
    assert result.status == "ok"
    assert [s.plugin for s in result.steps] == ["boltz2", "haddock3"]
    assert all(s.status == "ok" for s in result.steps)
    # boltz2 step: adapter defaults applied (no step settings in pipeline1)
    boltz_cmd = cmds[0]
    assert boltz_cmd[boltz_cmd.index("--accelerator") + 1] == "gpu"
    assert boltz_cmd[boltz_cmd.index("--devices") + 1] == "1"
    assert boltz_cmd[boltz_cmd.index("--recycling_steps") + 1] == "3"
    assert boltz_cmd[boltz_cmd.index("--output_format") + 1] == "pdb"
    # haddock3 step: receptor = boltz2's named output, ligand = PDB id (fetched)
    haddock_cmd = cmds[1]
    workdir_h = real_project / "cache" / "work" / RECORD_ID / "haddock3"
    assert haddock_cmd[5] == "python"
    assert haddock_cmd[6] == str(workdir_h / "haddock3_wrapper.py")
    assert haddock_cmd[7] == str(workdir_h / "input" / "receptor.pdb")
    assert haddock_cmd[8] == str(workdir_h / "input" / "ligand.pdb")
    assert haddock_cmd[9] == str(workdir_h / "output")
    # the receptor is boltz2's predicted structure (copied, .pdb content)
    assert (workdir_h / "input" / "receptor.pdb").read_text() == "boltz structure\n"
    # both steps' named outputs captured
    io_boltz = json.loads(
        (real_project / "cache" / "work" / RECORD_ID / "boltz2" / "io.json").read_text()
    )
    assert io_boltz["outputs"]["predicted_structure"].endswith("protein_model_0.pdb")
    io_haddock = json.loads(
        (real_project / "cache" / "work" / RECORD_ID / "haddock3" / "io.json").read_text()
    )
    assert io_haddock["outputs"]["ranked_structures"].endswith("cluster_1_model_1.pdb")
    # record saved with artifacts from both steps
    saved = ProteinRecord.from_json(
        (real_project / "cache" / "records" / RECORD_ID / "record.json").read_text()
    )
    assert saved.artifacts["boltz2"]
    assert saved.artifacts["haddock3"]
    # summary + artifact copies exported
    assert (real_project / "exports" / RECORD_ID / "pipeline1" / "summary.md").exists()


def test_cli_run_real_pipeline1_set(real_project, monkeypatch):
    """pifbif run pipeline1 <record> --set k=v overrides the real pipeline."""
    _make_real_record(real_project)
    cmds: list[list[str]] = []
    _install_fake_execute_real(monkeypatch, cmds)
    _fake_urlretrieve(monkeypatch)
    monkeypatch.setattr(pipelines_mod, "is_installed", lambda p, config=None: True)
    # fully provisioned machine: the envs exist (see test_run_real_pipeline1_ok)
    monkeypatch.setattr(runner_mod, "conda_env_exists", lambda env: True)

    result = runner.invoke(
        app, ["run", "pipeline1", RECORD_ID, "--set", "recycling_steps=5"]
    )
    assert result.exit_code == 0, result.output
    # --set recycling_steps=5 beat the adapter default (3)
    boltz_cmd = cmds[0]
    assert boltz_cmd[boltz_cmd.index("--recycling_steps") + 1] == "5"


# ---------------------------------------------------------------------------
# Run-time conda env auto-create (P2) for external steps
# ---------------------------------------------------------------------------

def _record_install_run(monkeypatch, ok: bool = True) -> list[list[str]]:
    """Replace ``install_mod._run`` with a recorder; return the command log."""
    cmds: list[list[str]] = []

    def fake_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        cmds.append(list(cmd))
        notes.append("running: " + " ".join(cmd))
        return ok

    monkeypatch.setattr(install_mod, "_run", fake_run)
    return cmds


def test_pipeline_auto_creates_missing_envs(project, monkeypatch):
    """External steps with missing envs provision them (env-only) before running."""
    cfg = Config.load()
    rec = _make_record(project)
    adapter_cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, adapter_cmds)
    install_cmds = _record_install_run(monkeypatch)
    result = run_pipeline(
        "pipeline1", rec, cfg, HttpClient(cfg), _registry(cfg),
        overrides={"ligand": "1ABC"},
    )
    assert result.status == "ok"
    # both demo envs were auto-created (minimal python envs: no install spec)
    created = {c[c.index("-n") + 1] for c in install_cmds if c[:2] == ["conda", "create"]}
    assert {"demo_a_env", "demo_b_env"} <= created
    # ...and the pipeline still ran both adapter steps
    assert len(adapter_cmds) == 2


def test_pipeline_env_missing_when_auto_create_disabled(project, monkeypatch):
    (project / ".pifbif.yaml").write_text("auto_create_envs: false\n")
    cfg = Config.load()
    rec = _make_record(project)
    adapter_cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, adapter_cmds)
    install_cmds = _record_install_run(monkeypatch)
    result = run_pipeline(
        "pipeline1", rec, cfg, HttpClient(cfg), _registry(cfg),
        overrides={"ligand": "1ABC"},
    )
    assert result.status == "error"
    assert result.failed_step == "demo_a"
    assert "conda env 'demo_a_env' not found" in result.steps[0].error
    assert install_cmds == []  # nothing provisioned
    assert adapter_cmds == []  # nothing executed


def test_pipeline_per_plugin_auto_create_setting(project, monkeypatch):
    """plugins.<name>.auto_create_envs beats the top-level setting."""
    (project / ".pifbif.yaml").write_text(
        "auto_create_envs: true\nplugins:\n  demo_a:\n    auto_create_envs: false\n"
    )
    cfg = Config.load()
    rec = _make_record(project)
    adapter_cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, adapter_cmds)
    install_cmds = _record_install_run(monkeypatch)
    result = run_pipeline(
        "pipeline1", rec, cfg, HttpClient(cfg), _registry(cfg),
        overrides={"ligand": "1ABC"},
    )
    assert result.status == "error"
    assert result.failed_step == "demo_a"  # demo_a opted out; demo_b never ran
    assert install_cmds == []


def test_cli_run_no_auto_create_env(project, monkeypatch):
    _make_record(project)
    adapter_cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, adapter_cmds)
    install_cmds = _record_install_run(monkeypatch)
    result = runner.invoke(
        app, ["run", "pipeline1", RECORD_ID, "--set", "ligand=1ABC",
              "--no-auto-create-env"]
    )
    assert result.exit_code == 1
    assert "failed at step: demo_a" in result.output
    assert install_cmds == []


def test_cli_run_auto_create_env_overrides_config_off(project, monkeypatch):
    (project / ".pifbif.yaml").write_text("auto_create_envs: false\n")
    _make_record(project)
    adapter_cmds: list[list[str]] = []
    _install_fake_execute(monkeypatch, adapter_cmds)
    install_cmds = _record_install_run(monkeypatch)
    result = runner.invoke(
        app, ["run", "pipeline1", RECORD_ID, "--set", "ligand=1ABC", "--auto-create-env"]
    )
    assert result.exit_code == 0, result.output
    created = {c[c.index("-n") + 1] for c in install_cmds if c[:2] == ["conda", "create"]}
    assert {"demo_a_env", "demo_b_env"} <= created


# ---------------------------------------------------------------------------
# Batch run lock (concurrent-run safety)
# ---------------------------------------------------------------------------

class _InProcPlugin(BasePlugin):
    """Minimal in-process plugin for batch-pipeline lock tests."""

    name = "demo_inproc"
    version = "0.1.0"
    conda_env = None

    def __init__(self):
        self.calls = 0

    def run(self, record, ctx):
        self.calls += 1
        return PluginResult(status="ok", data={"ran": True})


def test_run_lock_excludes_second_holder(tmp_path):
    """flock mutual exclusion: a second acquire fails; it succeeds after the
    first holder releases."""
    lock_path = tmp_path / "locks" / "batch_x.lock"
    l1 = RunLock(lock_path)
    l1.acquire()
    try:
        l2 = RunLock(lock_path)
        with pytest.raises(RunLockError):
            l2.acquire()
    finally:
        l1.release()
    l2 = RunLock(lock_path)
    l2.acquire()
    l2.release()


def test_run_lock_released_on_context_exit(tmp_path):
    """The lock is released when the context manager exits."""
    lock_path = tmp_path / "locks" / "batch_y.lock"
    with RunLock(lock_path):
        pass
    l2 = RunLock(lock_path)
    l2.acquire()
    l2.release()


def test_run_batch_pipeline_lock_excludes_concurrent(project):
    """A second concurrent run of the same batch is rejected (flock); after
    the holder releases, the run proceeds."""
    cfg = Config.load()
    (project / "pipelines" / "batch1.yaml").write_text(yaml.safe_dump({
        "name": "batch1",
        "batch": True,
        "steps": [{"plugin": "demo_inproc"}],
    }))
    rec = _make_record(project)
    plugin = _InProcPlugin()
    reg = PluginRegistry()
    reg.register(plugin)

    lock = RunLock(cfg.cache_dir / "locks" / "batch_x.lock")
    lock.acquire()
    try:
        with pytest.raises(PipelineError):
            run_batch_pipeline("batch1", [rec], cfg, HttpClient(cfg),
                              reg, batch_id="batch_x")
    finally:
        lock.release()
    assert plugin.calls == 0  # nothing ran while the lock was held

    result = run_batch_pipeline("batch1", [rec], cfg, HttpClient(cfg),
                               reg, batch_id="batch_x")
    assert result.status == "ok"
    assert plugin.calls == 1
