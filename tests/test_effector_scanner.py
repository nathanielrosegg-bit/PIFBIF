"""Effector_scanner1 pipeline tests (offline).

Covers:

* ``pifbif/effector_scan.py`` — FASTA parsing, record + batch manifest
  building (roles, id dedupe, error cases)
* CLI ``effector-gather``
* pipeline loading (``Effector_scanner1``)
* ``effector_scanner`` orchestrator — PPI scan -> threshold filter -> BOLTZ2
  monomers -> PPLM-Contact -> HADDOCK3 (restrained), with outputs directed to
  ``<input_dir>/output/``; faked subprocesses, per-pair failure isolation,
  and resume guards

All tests run offline: no conda envs, GPUs, or network.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
from pathlib import Path

import pytest
from typer.testing import CliRunner

import pifbif.adapter as adapter_mod
import pifbif.effector_scan as effector_scan_mod
import pifbif.msa_cache as msa_cache_mod
import pifbif.pipelines as pipelines_mod
import pifbif.reuse as reuse
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.plugins.base import PluginContext
from pifbif.plugins.effector_scanner import EffectorScannerPlugin

runner = CliRunner()


@pytest.fixture
def isolated_dirs(tmp_path, monkeypatch):
    """Point cache/ and exports/ at a temp dir (AGENTS.md: no temp files elsewhere)."""
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(tmp_path / "exports"))
    return tmp_path


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _make_input_folder(root: Path, n_eff: int = 2, n_gen: int = 2) -> Path:
    """Write a fake input folder: effectors.fasta + genome.fasta."""
    d = root / "scan_input"
    d.mkdir(parents=True, exist_ok=True)
    eff_lines = [f">eff{i} effector protein {i}\n{'MKTAYIAK' * 3}\n"
                 for i in range(1, n_eff + 1)]
    gen_lines = [f">gen{i} genome protein {i}\n{'ACDEFGHIK' * 4}\n"
                 for i in range(1, n_gen + 1)]
    (d / "effectors.fasta").write_text("".join(eff_lines))
    (d / "genome.fasta").write_text("".join(gen_lines))
    return d


def _make_scan_record(root: Path, record_id: str, role: str,
                      seq: str) -> ProteinRecord:
    rec = ProteinRecord(record_id=record_id, query=Query(type="file", value="scan"))
    rec.set_sequence(seq, "file")
    rec.flags["effector_scanner"] = {
        "role": role, "name": record_id,
        "source_file": "effectors.fasta" if role == "effector" else "genome.fasta",
    }
    d = root / "cache" / "records" / record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    return rec


def _write_batch_manifest(cfg, batch_id: str, input_dir: Path,
                          record_ids: list[str]) -> None:
    d = cfg.cache_dir / "records" / "batches"
    d.mkdir(parents=True, exist_ok=True)
    manifest = {
        "batch_id": batch_id,
        "query": str(input_dir),
        "query_type": "effector_scan",
        "organism": None,
        "created_at": "2026-10-13T00:00:00Z",
        "input_dir": str(input_dir),
        "n_effectors": 2,
        "n_genome": 2,
        "record_ids": record_ids,
    }
    (d / f"{batch_id}.json").write_text(json.dumps(manifest, indent=2))


def _scan_ctx(cfg, root: Path, input_dir: Path,
              batch_id: str = "batch_scan") -> PluginContext:
    """Build 2 effectors + 2 genome records, a batch manifest, and a ctx."""
    eff1 = _make_scan_record(root, "eff_E1", "effector", "MKTAYIAK")
    eff2 = _make_scan_record(root, "eff_E2", "effector", "ACDEFGHI")
    gen1 = _make_scan_record(root, "gen_G1", "genome", "KLMNPQRST")
    gen2 = _make_scan_record(root, "gen_G2", "genome", "VWY")
    _write_batch_manifest(cfg, batch_id, input_dir,
                          ["eff_E1", "eff_E2", "gen_G1", "gen_G2"])
    return PluginContext(cfg, HttpClient(cfg), record=eff1,
                         records=[eff1, eff2, gen1, gen2],
                         settings={"batch_id": batch_id})


def _fake_run_cmd(self, ctx, cmd, label, env=None, log_path=None,
                  timeout=None):
    """Stand-in for the orchestrator's subprocess runner."""
    cmd_str = " ".join(cmd)
    if "ppi_batch.py" in cmd_str:
        i = cmd.index("score")
        pairs = json.loads(Path(cmd[i + 1]).read_text())
        ppi_dir = Path(cmd[i + 2])
        ppi_dir.mkdir(parents=True, exist_ok=True)
        scores = []
        for p in pairs:
            # One high-scoring pair, the rest low (deterministic).
            score = 0.97 if (p["a"] == "eff_E1" and p["b"] == "gen_G1") else 0.5
            scores.append({"a": p["a"], "b": p["b"], "score": score})
        (ppi_dir / "ppi_scores.json").write_text(json.dumps(scores))
    elif "run_pplm-contact.py" in cmd_str:
        # NOTE: must be tested before "boltz" — the monomer PDB paths in this
        # cmd contain "boltz" directory names.
        out_dir = Path(cmd[cmd.index("--n_cpu") - 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / f"{out_dir.name}.pred_contact.txt").write_text(
            "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
            "1         69:A      ALA       76:B      ASN       0.9                  \n"
        )
    elif "boltz" in cmd_str:
        out_dir = Path(cmd[cmd.index("--out_dir") + 1])
        pred = out_dir / "boltz_results_protein" / "predictions" / "protein"
        pred.mkdir(parents=True, exist_ok=True)
        (pred / "protein_model_0.pdb").write_text("ATOM      1  N   ALA A   1\nEND\n")
    if log_path is not None:
        # mirror the real _run_cmd: tee the command output to log_path
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(f"command: {' '.join(cmd)}\nexit: 0\n")
    return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")


def _fake_run_step(plugin, record, config, workdir, inputs=None, settings=None,
                   user_settings=None, upstream=None, overrides=None, context="",
                   extra_env=None, config_path=None):
    """Stand-in for adapter.run_step (boltz2 / pplm / haddock3).

    boltz2: writes the top model PDB (flat layout, --out_dir = workdir).
    pplm:   writes the contact txt (flat layout, output_folder = workdir).
    haddock3: writes fake models + log.
    """
    workdir = Path(workdir)
    name = getattr(plugin, "name", "")
    if name == "boltz2":
        pred = workdir / "boltz_results_protein" / "predictions" / "protein"
        pred.mkdir(parents=True, exist_ok=True)
        (pred / "protein_model_0.pdb").write_text(
            "ATOM      1  N   ALA A   1\nEND\n")
        return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                "error": None, "command": "boltz predict (fake)"}
    if name == "pplm":
        (workdir / f"{workdir.name}.pred_contact.txt").write_text(
            "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
            "1         69:A      ALA       76:B      ASN       0.9                  \n"
        )
        return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                "error": None, "command": "run_pplm-contact.py (fake)"}
    run_dir = workdir / "output" / "haddock3_run"
    (run_dir / "seletopclusts").mkdir(parents=True, exist_ok=True)
    for m in (1, 2):
        (run_dir / "seletopclusts" / f"cluster_{m}_model_1.pdb").write_text(
            "ATOM      1  N   A   1\nEND\n"
        )
    (run_dir / "log").write_text("fake haddock3 log\n")
    return {"status": "ok", "inputs": inputs or {}, "outputs": {}, "error": None}


def _ppi_scan_all(self, ctx, effectors, genomes, work_root, logs_root,
                  settings, score: float = 0.97) -> dict:
    """Deterministic stand-in for the PPI scan: every pair gets `score`."""
    ppi_dir = work_root / "ppi"
    ppi_dir.mkdir(parents=True, exist_ok=True)
    scores = [{"a": e.record_id, "b": g.record_id, "score": score}
              for e in effectors for g in genomes]
    (ppi_dir / "ppi_scores.json").write_text(json.dumps(scores))
    return {f"{s['a']}__{s['b']}": s["score"] for s in scores}


# ---------------------------------------------------------------------------
# 1. FASTA parsing + manifest building
# ---------------------------------------------------------------------------

def test_read_fasta_all(tmp_path):
    p = tmp_path / "x.fasta"
    p.write_text(
        ">a first protein\nMKTAYIAK\n\n"
        ">b second protein\nACDE\nFGHI\n"
        ">c third\nK\n"
    )
    out = effector_scan_mod.read_fasta_all(p)
    assert out == [("a first protein", "MKTAYIAK"),
                   ("b second protein", "ACDEFGHI"),
                   ("c third", "K")]


def test_read_fasta_all_empty(tmp_path):
    p = tmp_path / "empty.fasta"
    p.write_text("")
    assert effector_scan_mod.read_fasta_all(p) == []


def test_build_manifest(isolated_dirs, tmp_path):
    cfg = Config.load()
    d = _make_input_folder(tmp_path, n_eff=2, n_gen=2)
    batch_id, n_eff, n_gen = effector_scan_mod.build_manifest(cfg, d)
    assert batch_id.startswith("effscan_")
    assert (n_eff, n_gen) == (2, 2)

    manifest = json.loads(
        (cfg.cache_dir / "records" / "batches" / f"{batch_id}.json").read_text()
    )
    assert manifest["input_dir"] == str(d.resolve())
    assert len(manifest["record_ids"]) == 4
    eff_ids = [r for r in manifest["record_ids"] if r.startswith("eff_")]
    gen_ids = [r for r in manifest["record_ids"] if r.startswith("gen_")]
    assert len(eff_ids) == 2 and len(gen_ids) == 2

    rec = ProteinRecord.from_json(
        (cfg.cache_dir / "records" / eff_ids[0] / "record.json").read_text()
    )
    es = rec.flags["effector_scanner"]
    assert es["role"] == "effector"
    assert es["source_file"] == "effectors.fasta"
    assert rec.sequence.seq == "MKTAYIAK" * 3


def test_build_manifest_dedupes_ids(isolated_dirs, tmp_path):
    cfg = Config.load()
    d = tmp_path / "dup"
    d.mkdir()
    (d / "effectors.fasta").write_text(">X first\nMKT\n>X duplicate\nACD\n")
    (d / "genome.fasta").write_text(">X genome\nKLM\n")
    batch_id, _, _ = effector_scan_mod.build_manifest(cfg, d)
    manifest = json.loads(
        (cfg.cache_dir / "records" / "batches" / f"{batch_id}.json").read_text()
    )
    ids = manifest["record_ids"]
    assert len(ids) == len(set(ids)) == 3
    # the colliding effector id got a numeric suffix
    assert "eff_X_2" in ids


def test_build_manifest_missing_file(isolated_dirs, tmp_path):
    cfg = Config.load()
    d = tmp_path / "nogenome"
    d.mkdir()
    (d / "effectors.fasta").write_text(">a\nMKT\n")
    with pytest.raises(FileNotFoundError):
        effector_scan_mod.build_manifest(cfg, d)


def test_build_manifest_empty_fasta(isolated_dirs, tmp_path):
    cfg = Config.load()
    d = tmp_path / "empty"
    d.mkdir()
    (d / "effectors.fasta").write_text("")
    (d / "genome.fasta").write_text(">a\nMKT\n")
    with pytest.raises(ValueError):
        effector_scan_mod.build_manifest(cfg, d)


def test_cli_effector_gather(isolated_dirs, tmp_path):
    d = _make_input_folder(tmp_path, n_eff=2, n_gen=3)
    res = runner.invoke(app, ["effector-gather", str(d)])
    assert res.exit_code == 0, res.output
    assert "effector-scanner batch" in res.output
    assert "2 effectors x 3 genome proteins" in res.output
    assert "pifbif run Effector_scanner1" in res.output


def test_cli_effector_gather_missing(tmp_path):
    res = runner.invoke(app, ["effector-gather", str(tmp_path / "nope")])
    assert res.exit_code != 0
    assert "missing input file" in res.output


# ---------------------------------------------------------------------------
# 2. pipeline loading
# ---------------------------------------------------------------------------

def test_load_pipeline_effector_scanner1(isolated_dirs):
    spec = pipelines_mod.load_pipeline("Effector_scanner1", Config.load())
    assert spec.get("batch") is True
    assert [s["plugin"] for s in spec["steps"]] == ["effector_scanner"]


# ---------------------------------------------------------------------------
# 3. orchestrator (faked subprocesses)
# ---------------------------------------------------------------------------

def test_effector_scanner_faked(isolated_dirs, monkeypatch, tmp_path):
    cfg = Config.load()
    root = isolated_dirs
    input_dir = _make_input_folder(tmp_path)
    ctx = _scan_ctx(cfg, root, input_dir)

    monkeypatch.setattr(EffectorScannerPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    result = EffectorScannerPlugin().run(ctx.record, ctx)
    assert result.status == "ok", result.error
    assert result.data["n_qualifying"] == 1
    assert result.data["n_ok"] == 1

    # outputs land in <input_dir>/output/
    out = input_dir / "output"
    assert (out / "manifest.json").exists()
    assert (out / "summary.md").exists()
    assert (out / "ppi_scores.json").exists()
    assert (out / "qualifying_pairs.json").exists()
    # only the qualifying pair's proteins got structures
    assert (out / "monomers" / "eff_E1.pdb").exists()
    assert (out / "monomers" / "gen_G1.pdb").exists()
    assert not (out / "monomers" / "eff_E2.pdb").exists()
    assert (out / "contacts" / "eff_E1__gen_G1.pred_contact.txt").exists()
    dock = out / "docking" / "eff_E1__gen_G1"
    assert (dock / "top1_model.pdb").exists()
    assert (dock / "haddock3.log").exists()

    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["n_pairs_scanned"] == 4
    assert manifest["n_qualifying_pairs"] == 1
    e = manifest["entries"][0]
    assert e["pair"] == "eff_E1__gen_G1"
    assert e["ppi_score"] == 0.97
    assert e["status"] == "ok"
    assert len(e["docking"]["restrained"]) == 2

    # the full PPI table is exported, sorted by score desc
    scores = json.loads((out / "ppi_scores.json").read_text())
    assert len(scores) == 4
    assert scores[0]["score"] == 0.97
    assert scores[-1]["score"] == 0.5

    # per-stage logs
    logs = (cfg.cache_dir / "work" / "batch_batch_scan" / "effector_scanner"
            / "logs" / "eff_E1__gen_G1")
    assert (logs / "boltz_effector.log").exists()
    assert (logs / "boltz_genome.log").exists()
    assert (logs / "contact.log").exists()
    assert (logs / "haddock3_restrained.log").exists()
    assert (cfg.cache_dir / "work" / "batch_batch_scan" / "effector_scanner"
            / "logs" / "ppi_scan.log").exists()


def test_effector_scanner_no_qualifying(isolated_dirs, monkeypatch, tmp_path):
    cfg = Config.load()
    root = isolated_dirs
    input_dir = _make_input_folder(tmp_path)
    ctx = _scan_ctx(cfg, root, input_dir)

    monkeypatch.setattr(EffectorScannerPlugin, "_ppi_scan",
                        lambda self, *a, **k: _ppi_scan_all(self, *a, **k, score=0.5))

    result = EffectorScannerPlugin().run(ctx.record, ctx)
    assert result.status == "ok", result.error
    assert result.data["n_qualifying"] == 0

    out = input_dir / "output"
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["n_qualifying_pairs"] == 0
    assert manifest["entries"] == []
    # the full score table is still exported
    scores = json.loads((out / "ppi_scores.json").read_text())
    assert len(scores) == 4


def test_effector_scanner_ppi_scan_reuse_hash_mismatch(isolated_dirs,
                                                       monkeypatch, tmp_path):
    """Scores from a different pair set are NOT reused (hash guard): the
    scan re-runs and pairs.sha256 is refreshed to the current pair set."""
    cfg = Config.load()
    root = isolated_dirs
    input_dir = _make_input_folder(tmp_path)
    ctx = _scan_ctx(cfg, root, input_dir)
    work_root = cfg.cache_dir / "work" / "batch_batch_scan" / "effector_scanner"
    ppi_dir = work_root / "ppi"
    ppi_dir.mkdir(parents=True)
    # stale scores for a DIFFERENT pair set (same count: the old
    # existence-only guard would have wrongly reused these)
    (ppi_dir / "pairs.json").write_text(json.dumps(
        [{"a": "eff_E1", "b": "gen_G9", "seq_a": "MKTAYIAK",
          "seq_b": "ZZZZZZZZ"}]))
    (ppi_dir / "ppi_scores.json").write_text(json.dumps(
        [{"a": "eff_E1", "b": "gen_G9", "score": 0.1}]))
    (ppi_dir / "pairs.sha256").write_text("0" * 64)

    effectors = [r for r in ctx.records
                 if r.flags.get("effector_scanner", {}).get("role") == "effector"]
    genomes = [r for r in ctx.records
               if r.flags.get("effector_scanner", {}).get("role") == "genome"]
    monkeypatch.setattr(EffectorScannerPlugin, "_run_cmd", _fake_run_cmd)
    scores = EffectorScannerPlugin()._ppi_scan(
        ctx, effectors, genomes, work_root, work_root / "logs", {})
    # the re-run scored the CURRENT pair set (fake: eff_E1__gen_G1 = 0.97)
    assert scores["eff_E1__gen_G1"] == 0.97
    assert scores["eff_E1__gen_G2"] == 0.5
    # hash file refreshed to the current pair set
    pairs = [{"a": e.record_id, "b": g.record_id,
              "seq_a": e.sequence.seq, "seq_b": g.sequence.seq}
             for e in effectors for g in genomes]
    pairs_bytes = json.dumps(pairs).encode()
    assert (ppi_dir / "pairs.sha256").read_text() == \
        hashlib.sha256(pairs_bytes).hexdigest()


def test_effector_scanner_pair_failure_isolated(isolated_dirs, monkeypatch,
                                               tmp_path):
    """One failing pair must not sink the other pairs."""
    cfg = Config.load()
    root = isolated_dirs
    input_dir = _make_input_folder(tmp_path)
    ctx = _scan_ctx(cfg, root, input_dir)

    real_boltz = EffectorScannerPlugin._boltz

    def flaky_boltz(self, ctx_, seq, out_dir, settings, label, log_path=None,
                    invalidate=()):
        if "eff_E2" in label:
            raise RuntimeError("boltz OOM (simulated)")
        return real_boltz(self, ctx_, seq, out_dir, settings, label, log_path,
                          invalidate=invalidate)

    monkeypatch.setattr(EffectorScannerPlugin, "_ppi_scan",
                        lambda self, *a, **k: _ppi_scan_all(self, *a, **k))
    monkeypatch.setattr(EffectorScannerPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    monkeypatch.setattr(EffectorScannerPlugin, "_boltz", flaky_boltz)

    result = EffectorScannerPlugin().run(ctx.record, ctx)
    assert result.status == "ok", result.error
    assert result.data["n_ok"] == 2
    assert result.data["n_failed"] == 2

    out = input_dir / "output"
    manifest = json.loads((out / "manifest.json").read_text())
    by_pair = {e["pair"]: e for e in manifest["entries"]}
    assert by_pair["eff_E1__gen_G1"]["status"] == "ok"
    assert by_pair["eff_E1__gen_G2"]["status"] == "ok"
    assert by_pair["eff_E2__gen_G1"]["status"] == "error"
    assert "OOM" in by_pair["eff_E2__gen_G1"]["error"]
    # the failed pair still gets a status file in the output folder
    assert (out / "docking" / "eff_E2__gen_G1" / "status.txt").exists()


def test_effector_scanner_resumes_completed_pair(isolated_dirs, monkeypatch,
                                                 tmp_path):
    """A pair whose monomers, contact, and HADDOCK3 models already exist is
    not re-run."""
    cfg = Config.load()
    root = isolated_dirs
    input_dir = _make_input_folder(tmp_path)
    ctx = _scan_ctx(cfg, root, input_dir)

    # Pre-create the qualifying pair's monomers + contact + haddock3 models,
    # each with its completion marker (resume requires done.json).
    work_root = cfg.cache_dir / "work" / "batch_batch_scan" / "effector_scanner"
    for pid in ("eff_E1", "gen_G1"):
        mon_dir = work_root / "monomers" / pid
        pred = mon_dir / "boltz_results_protein" / "predictions" / "protein"
        pred.mkdir(parents=True)
        (pred / "protein_model_0.pdb").write_text("ATOM      1  N   A   1\nEND\n")
        reuse.write_done(mon_dir, [pred / "protein_model_0.pdb"])
    contact_dir = work_root / "pairs" / "eff_E1__gen_G1" / "contact"
    contact_dir.mkdir(parents=True)
    (contact_dir / "contact.pred_contact.txt").write_text("Rank\n")
    reuse.write_done(contact_dir, [contact_dir / "contact.pred_contact.txt"])
    dock_dir = work_root / "pairs" / "eff_E1__gen_G1" / "haddock3"
    run_dir = dock_dir / "output" / "haddock3_run" / "seletopclusts"
    run_dir.mkdir(parents=True)
    (run_dir / "cluster_1_model_1.pdb").write_text("ATOM      1  N   A   1\nEND\n")
    reuse.write_done(dock_dir, [run_dir / "cluster_1_model_1.pdb"])

    calls: list[str] = []

    def counting_run_step(plugin, record, config, workdir, inputs=None,
                          settings=None, user_settings=None, upstream=None,
                          overrides=None, context="", extra_env=None,
                          config_path=None):
        calls.append(str(workdir))
        return _fake_run_step(plugin, record, config, workdir, inputs,
                              settings, user_settings, upstream, overrides,
                              context, extra_env, config_path)

    monkeypatch.setattr(EffectorScannerPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", counting_run_step)

    result = EffectorScannerPlugin().run(ctx.record, ctx)
    assert result.status == "ok", result.error
    # nothing was re-docked
    assert calls == []
    out = input_dir / "output"
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["entries"][0]["status"] == "ok"


def test_effector_scanner_contact_marker_written(isolated_dirs, monkeypatch,
                                                 tmp_path):
    """_contact writes done.json after success; a partial output without the
    marker is not reusable (is_complete is False until the marker lands)."""
    cfg = Config.load()
    root = isolated_dirs
    eff = _make_scan_record(root, "eff_E1", "effector", "MKTAYIAK")
    gen = _make_scan_record(root, "gen_G1", "genome", "KLMNPQRST")
    ctx = PluginContext(cfg, HttpClient(cfg), record=eff, records=[eff, gen],
                        settings={"batch_id": "batch_scan"})
    work_root = cfg.cache_dir / "work" / "batch_batch_scan" / "effector_scanner"
    contact_dir = work_root / "pairs" / "eff_E1__gen_G1" / "contact"

    # partial contact txt left by a killed run (no done.json)
    contact_dir.mkdir(parents=True)
    (contact_dir / "contact.pred_contact.txt").write_text("Rank\n1\n")
    assert not reuse.is_complete(contact_dir)

    mon_a = tmp_path / "monA.pdb"
    mon_b = tmp_path / "monB.pdb"
    mon_a.write_text("ATOM      1  N   ALA A   1\nEND\n")
    mon_b.write_text("ATOM      1  N   ALA B   1\nEND\n")

    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    txt = EffectorScannerPlugin()._contact(
        ctx, mon_a, mon_b, contact_dir,
        {"contact_n_cpu": 4, "contact_gpu_id": "cpu"},
        tmp_path / "contact.log")
    assert txt == contact_dir / "contact.pred_contact.txt"
    # marker written after success -> the output is now reusable
    assert reuse.is_complete(contact_dir)


def test_effector_scanner_msa_cache(isolated_dirs, monkeypatch, tmp_path):
    """_contact stages cached MSAs into the workspace (so PPLM skips the
    HHblits search) and stores fresh MSAs back into the shared cache."""
    cfg = Config.load()
    root = isolated_dirs
    eff = _make_scan_record(root, "eff_E1", "effector", "MKTAYIAK")
    gen = _make_scan_record(root, "gen_G1", "genome", "KLMNPQRST")
    ctx = PluginContext(cfg, HttpClient(cfg), record=eff, records=[eff, gen],
                        settings={"batch_id": "batch_scan"})
    contact_dir = (cfg.cache_dir / "work" / "batch_batch_scan"
                   / "effector_scanner" / "pairs" / "eff_E1__gen_G1" / "contact")

    mon_a = tmp_path / "monA.pdb"
    mon_b = tmp_path / "monB.pdb"
    mon_a.write_text(
        "ATOM      1  N   ALA A   1\nATOM      2  N   ARG A   2\n"
        "ATOM      3  N   ASN A   3\nEND\n")
    mon_b.write_text(
        "ATOM      1  N   GLY A   1\nATOM      2  N   CYS A   2\n"
        "ATOM      3  N   PHE A   3\nEND\n")

    key_a = msa_cache_mod.msa_key(
        msa_cache_mod.pdb_sequence(mon_a), msa_cache_mod.DEFAULT_UNIREF30_PREFIX)
    key_b = msa_cache_mod.msa_key(
        msa_cache_mod.pdb_sequence(mon_b), msa_cache_mod.DEFAULT_UNIREF30_PREFIX)

    # Pre-populate the cache for monomer A only.
    src_a = tmp_path / "cached_a.a3m"
    src_a.write_text(">target 3\nARN\n")
    msa_cache_mod.store_msa(cfg.cache_dir, key_a, src_a)

    def pplm_like_run_step(plugin, record, config, workdir, inputs=None,
                           settings=None, user_settings=None, upstream=None,
                           overrides=None, context="", extra_env=None,
                           config_path=None):
        # Simulate run_pplm-contact.py: skip HHblits when the target's
        # .a3m already exists; always write the contact txt.
        out_dir = Path(workdir)
        out_dir.mkdir(parents=True, exist_ok=True)
        if not (out_dir / "monB.a3m").exists():
            (out_dir / "monB.a3m").write_text(">target 3\nGCF\n")
        (out_dir / f"{out_dir.name}.pred_contact.txt").write_text("Rank\n1\n")
        return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                "error": None}

    monkeypatch.setattr(adapter_mod, "run_step", pplm_like_run_step)
    txt = EffectorScannerPlugin()._contact(
        ctx, mon_a, mon_b, contact_dir,
        {"contact_n_cpu": 4, "contact_gpu_id": "cpu"},
        tmp_path / "contact.log")
    assert txt == contact_dir / "contact.pred_contact.txt"

    # monA's cached MSA was staged into the workspace (PPLM skipped it)
    assert (contact_dir / "monA.a3m").read_text() == ">target 3\nARN\n"
    # monB's fresh MSA was stored back into the shared cache
    cached_b = msa_cache_mod.cached_msa(cfg.cache_dir, key_b)
    assert cached_b is not None
    assert cached_b.read_text() == ">target 3\nGCF\n"


def test_effector_scanner_msa_cache_disabled(isolated_dirs, monkeypatch,
                                             tmp_path):
    """msa_cache=false: nothing is staged before PPLM, nothing stored after."""
    cfg = Config.load()
    root = isolated_dirs
    eff = _make_scan_record(root, "eff_E1", "effector", "MKTAYIAK")
    ctx = PluginContext(cfg, HttpClient(cfg), record=eff, records=[eff],
                        settings={"batch_id": "batch_scan"})
    contact_dir = (cfg.cache_dir / "work" / "batch_batch_scan"
                   / "effector_scanner" / "pairs" / "eff_E1__gen_G1" / "contact")

    mon_a = tmp_path / "monA.pdb"
    mon_b = tmp_path / "monB.pdb"
    mon_a.write_text("ATOM      1  N   ALA A   1\nEND\n")
    mon_b.write_text("ATOM      1  N   GLY A   1\nEND\n")

    key_a = msa_cache_mod.msa_key(
        msa_cache_mod.pdb_sequence(mon_a), msa_cache_mod.DEFAULT_UNIREF30_PREFIX)
    key_b = msa_cache_mod.msa_key(
        msa_cache_mod.pdb_sequence(mon_b), msa_cache_mod.DEFAULT_UNIREF30_PREFIX)
    src_a = tmp_path / "cached_a.a3m"
    src_a.write_text(">target 1\nA\n")
    msa_cache_mod.store_msa(cfg.cache_dir, key_a, src_a)

    saw_a3m: list[bool] = []

    def pplm_like_run_step(plugin, record, config, workdir, inputs=None,
                           settings=None, user_settings=None, upstream=None,
                           overrides=None, context="", extra_env=None,
                           config_path=None):
        out_dir = Path(workdir)
        out_dir.mkdir(parents=True, exist_ok=True)
        saw_a3m.append((out_dir / "monA.a3m").exists())
        (out_dir / "monA.a3m").write_text(">target 1\nA\n")
        (out_dir / "monB.a3m").write_text(">target 1\nG\n")
        (out_dir / f"{out_dir.name}.pred_contact.txt").write_text("Rank\n1\n")
        return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                "error": None}

    monkeypatch.setattr(adapter_mod, "run_step", pplm_like_run_step)
    EffectorScannerPlugin()._contact(
        ctx, mon_a, mon_b, contact_dir,
        {"contact_n_cpu": 4, "contact_gpu_id": "cpu", "msa_cache": "false"},
        tmp_path / "contact.log")

    # nothing was staged before PPLM ran, and nothing was stored after
    assert saw_a3m == [False]
    assert msa_cache_mod.cached_msa(cfg.cache_dir, key_b) is None


def test_effector_scanner_shared_monomer_recompute_redo(isolated_dirs,
                                                        monkeypatch, tmp_path):
    """When a shared monomer model is recomputed because a cached MSA
    became available (1.5), previously processed pairs using it are
    re-run, so their contact/docking match the new model."""
    cfg = Config.load()
    root = isolated_dirs
    input_dir = _make_input_folder(tmp_path)
    ctx = _scan_ctx(cfg, root, input_dir)
    ctx.settings["msa_precompute"] = "false"  # the cache fills lazily

    # Pre-warm the MSA cache for both genomes (NOT the effector): the
    # effector's MSA only becomes available after the first pair's
    # contact stage.
    for rec in (ctx.records[2], ctx.records[3]):  # gen_G1, gen_G2
        key = msa_cache_mod.msa_key(rec.sequence.seq,
                                    msa_cache_mod.DEFAULT_UNIREF30_PREFIX)
        a3m = tmp_path / f"{rec.record_id}.a3m"
        a3m.write_text(f">{rec.record_id}\nACDE\n")
        msa_cache_mod.store_msa(cfg.cache_dir, key, a3m)

    # BOLTZ2 fake (via run_step) that models the YAML sequence (so the
    # monomer PDB's sequence matches the record's, like the real BOLTZ2).
    _ONE_TO_THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP",
                     "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY",
                     "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
                     "M": "MET", "F": "PHE", "P": "PRO", "S": "SER",
                     "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}

    # PPI fake: only the two eff_E1 pairs pass the 0.95 threshold, in this
    # order.
    def ppi_scan_two(self, ctx_, effectors, genomes, work_root, logs_root,
                     settings):
        ppi_dir = work_root / "ppi"
        ppi_dir.mkdir(parents=True, exist_ok=True)
        scores = []
        for e in effectors:
            for g in genomes:
                s = (0.99 if (e.record_id, g.record_id) == ("eff_E1", "gen_G1")
                     else 0.98 if (e.record_id, g.record_id)
                     == ("eff_E1", "gen_G2") else 0.5)
                scores.append({"a": e.record_id, "b": g.record_id, "score": s})
        (ppi_dir / "ppi_scores.json").write_text(json.dumps(scores))
        return {f"{s['a']}__{s['b']}": s["score"] for s in scores}

    # run_step fake: boltz2 writes a sequence-matching model PDB; pplm
    # writes both monomers' MSAs (simulating HHblits output) + the contact
    # txt and records the contact dir; haddock3 delegates to _fake_run_step.
    # _contact stores the fresh MSAs back into the shared cache itself.
    contact_dirs: list[Path] = []

    def seq_fake_run_step(plugin, record, config, workdir, inputs=None,
                          settings=None, user_settings=None, upstream=None,
                          overrides=None, context="", extra_env=None,
                          config_path=None):
        workdir = Path(workdir)
        name = getattr(plugin, "name", "")
        if name == "boltz2":
            yaml_path = workdir / "protein.yaml"
            m = re.search(r'sequence: "([A-Z]+)"', yaml_path.read_text())
            seq = m.group(1) if m else "A"
            pred = workdir / "boltz_results_protein" / "predictions" / "protein"
            pred.mkdir(parents=True, exist_ok=True)
            atoms = "".join(
                f"ATOM      {i + 1}  N   {_ONE_TO_THREE[c]} A   {i + 1}\n"
                for i, c in enumerate(seq))
            (pred / "protein_model_0.pdb").write_text(atoms + "END\n")
            return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                    "error": None}
        if name == "pplm":
            contact_dirs.append(workdir)
            (workdir / "monA.a3m").write_text(">monA\nACDE\n")
            (workdir / "monB.a3m").write_text(">monB\nACDE\n")
            (workdir / f"{workdir.name}.pred_contact.txt").write_text("Rank\n1\n")
            return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                    "error": None}
        return _fake_run_step(plugin, record, config, workdir, inputs,
                              settings, user_settings, upstream, overrides,
                              context, extra_env, config_path)

    monkeypatch.setattr(EffectorScannerPlugin, "_ppi_scan", ppi_scan_two)
    monkeypatch.setattr(EffectorScannerPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", seq_fake_run_step)

    result = EffectorScannerPlugin().run(ctx.record, ctx)
    assert result.status == "ok", result.error
    assert result.data["n_ok"] == 2

    work_root = cfg.cache_dir / "work" / "batch_batch_scan" / "effector_scanner"
    pair1_contact = work_root / "pairs" / "eff_E1__gen_G1" / "contact"
    pair2_contact = work_root / "pairs" / "eff_E1__gen_G2" / "contact"
    # pair 1's contact ran in the main loop AND again in the redo pass
    # (its stale artifacts were removed when the shared monomer was
    # recomputed); pair 2's contact ran once.
    assert contact_dirs.count(pair1_contact) == 2
    assert contact_dirs.count(pair2_contact) == 1

    # the shared effector monomer is now a cached-MSA model
    mon_e1 = work_root / "monomers" / "eff_E1"
    assert json.loads((mon_e1 / "msa_source.json").read_text()) == \
        {"msa": "cache"}

    # pair 1's final artifacts exist (re-run after the recompute)
    assert (pair1_contact / "contact.pred_contact.txt").exists()
    pair1_h3 = work_root / "pairs" / "eff_E1__gen_G1" / "haddock3"
    assert list((pair1_h3 / "output" / "haddock3_run" / "seletopclusts")
                .glob("*.pdb"))


def test_effector_scanner_missing_input_dir(isolated_dirs):
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_scan_record(root, "eff_E1", "effector", "MKTAYIAK")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_nomanifest"})
    result = EffectorScannerPlugin().run(rec, ctx)
    assert result.status == "error"
    assert "no input_dir" in result.error


def test_effector_scanner_input_dir_setting_fallback(isolated_dirs, monkeypatch,
                                                     tmp_path):
    """Without a batch manifest, the input_dir setting is used."""
    cfg = Config.load()
    root = isolated_dirs
    input_dir = _make_input_folder(tmp_path)
    eff1 = _make_scan_record(root, "eff_E1", "effector", "MKTAYIAK")
    gen1 = _make_scan_record(root, "gen_G1", "genome", "KLM")
    ctx = PluginContext(cfg, HttpClient(cfg), record=eff1,
                        records=[eff1, gen1],
                        settings={"batch_id": "batch_nomanifest",
                                  "input_dir": str(input_dir)})

    monkeypatch.setattr(EffectorScannerPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    result = EffectorScannerPlugin().run(eff1, ctx)
    assert result.status == "ok", result.error
    assert (input_dir / "output" / "manifest.json").exists()


def test_effector_scanner_needs_both_roles(isolated_dirs):
    cfg = Config.load()
    root = isolated_dirs
    eff1 = _make_scan_record(root, "eff_E1", "effector", "MKTAYIAK")
    ctx = PluginContext(cfg, HttpClient(cfg), record=eff1, records=[eff1],
                        settings={"batch_id": "batch_nomanifest",
                                  "input_dir": str(root)})
    result = EffectorScannerPlugin().run(eff1, ctx)
    assert result.status == "error"
    assert "both effectors and genome" in result.error
