"""pipeline1 batch-pipeline tests (offline).

Covers the batch machinery added for the pipeline1 production run:

* ``classify_query`` — all-digit queries are NCBI taxon ids (organism)
* ``gather`` writes a batch manifest for multi-record queries
* ``pipelines.py`` — ``batch: true`` loading, validation, execution
* CLI ``run <pipeline> <batch_id>`` dispatch
* ``pplm/ppi_batch.py`` — ``--dry_run`` scoring (no model, no GPU)
* haddock3 wrapper — PPLM-Contact txt -> TBL conversion (fake ``haddock3``)
* ``ppi_chain`` orchestrator — full flow with faked subprocesses

All tests run offline: no conda envs, GPUs, or network.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

import pifbif.adapter as adapter_mod
import pifbif.msa_cache as msa_cache_mod
import pifbif.pipeline as pipeline_mod
import pifbif.pipelines as pipelines_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.pipeline import classify_query
from pifbif.plugins import default_registry
from pifbif.plugins.base import PluginContext, PluginResult
from pifbif.plugins.ppi_chain import PpiChainPlugin
from pifbif.runner import PluginRunner

runner = CliRunner()

PPLM_BATCH_SCRIPT = (
    Path(pipeline_mod.__file__).resolve().parent / "plugins" / "pplm" / "ppi_batch.py"
)
HADDOCK3_WRAPPER_TPL = (
    Path(adapter_mod.__file__).resolve().parent
    / "plugins" / "haddock3" / "templates" / "haddock3_wrapper.py.tmpl"
)

SEQ = "MKTAYIAK"


@pytest.fixture
def isolated_dirs(tmp_path, monkeypatch):
    """Point cache/ and exports/ at a temp dir (AGENTS.md: no temp files elsewhere)."""
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(tmp_path / "exports"))
    return tmp_path


def _make_record(root: Path, record_id: str, seq: str = SEQ) -> ProteinRecord:
    rec = ProteinRecord(record_id=record_id, query=Query(type="accession", value=record_id))
    rec.set_sequence(seq, "file")
    d = root / "cache" / "records" / record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    return rec


def _entry(acc: str, seq: str = SEQ) -> dict:
    """Minimal UniProt search entry (shape of the live /uniprotkb/search payload)."""
    return {
        "primaryAccession": acc,
        "uniProtkbId": f"{acc}-1",
        "reviewed": True,
        "genes": [{"geneName": {"value": acc}}],
        "organism": {"taxonId": 562, "scientificName": "Escherichia coli"},
        "proteinDescription": {"recommendedName": {"fullName": {"value": f"Protein {acc}"}}},
        "sequence": {"value": seq},
    }


# ---------------------------------------------------------------------------
# 1. classify_query: organism (all-digit) queries
# ---------------------------------------------------------------------------

def test_classify_query_organism():
    assert classify_query("562") == ("organism", "562")
    assert classify_query("9606") == ("organism", "9606")
    # accessions / genes / files are unaffected
    assert classify_query("P00533") == ("accession", "P00533")
    assert classify_query("BRCA") == ("gene", "BRCA")


# ---------------------------------------------------------------------------
# 2. gather writes a batch manifest for multi-record queries
# ---------------------------------------------------------------------------

def test_gather_writes_batch_manifest(isolated_dirs, monkeypatch):
    sizes: list[int | None] = []
    monkeypatch.setattr(
        pipeline_mod, "search_uniprot",
        lambda ctx, q, size=None: (sizes.append(size),
                                   [_entry("E1"), _entry("E2", "MKTV")])[1],
    )
    monkeypatch.setattr(pipeline_mod, "fetch_references", lambda e, ctx: [])
    monkeypatch.setattr(pipeline_mod, "fetch_cds", lambda r, ctx: None)

    res = runner.invoke(app, ["gather", "562", "--plugins", "uniprot", "--limit", "50"])
    assert res.exit_code == 0, res.output
    assert "batch " in res.output
    # --limit is forwarded as the UniProt search size (otherwise the
    # configured search_size=5 would cap organism gathers at 5 records)
    assert sizes == [50]

    batches = list((isolated_dirs / "cache" / "records" / "batches").glob("*.json"))
    assert len(batches) == 1
    manifest = json.loads(batches[0].read_text())
    assert manifest["record_ids"] == ["E1", "E2"]
    assert manifest["query"] == "562"
    assert manifest["query_type"] == "organism"
    # records were saved under their accession ids
    for rid in ("E1", "E2"):
        assert (isolated_dirs / "cache" / "records" / rid / "record.json").exists()


def test_gather_single_record_no_batch(isolated_dirs, monkeypatch):
    monkeypatch.setattr(pipeline_mod, "search_uniprot", lambda ctx, q, size=None: [_entry("E1")])
    monkeypatch.setattr(pipeline_mod, "fetch_references", lambda e, ctx: [])
    monkeypatch.setattr(pipeline_mod, "fetch_cds", lambda r, ctx: None)

    res = runner.invoke(app, ["gather", "562", "--plugins", "uniprot", "--limit", "1"])
    assert res.exit_code == 0, res.output
    assert "batch " not in res.output
    assert not (isolated_dirs / "cache" / "records" / "batches").exists()


# ---------------------------------------------------------------------------
# 3. batch pipeline loading / validation
# ---------------------------------------------------------------------------

def test_load_pipeline_accepts_batch(isolated_dirs):
    spec = pipelines_mod.load_pipeline("pipeline1", Config.load())
    assert spec.get("batch") is True
    assert [s["plugin"] for s in spec["steps"]] == ["ppi_chain"]


def test_validate_batch_pipeline_rejects_external(isolated_dirs):
    cfg = Config.load()
    reg = default_registry(cfg)
    spec = {"steps": [{"plugin": "boltz2"}]}
    with pytest.raises(pipelines_mod.PipelineError, match="in-process"):
        pipelines_mod.validate_batch_pipeline("x", spec, reg, {})


def test_validate_batch_pipeline_rejects_record_refs(isolated_dirs):
    cfg = Config.load()
    reg = default_registry(cfg)
    spec = {"steps": [{"plugin": "ppi_chain", "inputs": {"x": "record.sequence.seq"}}]}
    with pytest.raises(pipelines_mod.PipelineError, match="record refs"):
        pipelines_mod.validate_batch_pipeline("x", spec, reg, {})


def test_validate_batch_pipeline_rejects_missing_var(isolated_dirs):
    cfg = Config.load()
    reg = default_registry(cfg)
    spec = {"steps": [{"plugin": "ppi_chain", "settings": {"ppi_threshold": "$threshold"}}]}
    with pytest.raises(pipelines_mod.PipelineError, match="--set"):
        pipelines_mod.validate_batch_pipeline("x", spec, reg, {})


# ---------------------------------------------------------------------------
# 4. run_batch_pipeline: in-process step over the record set
# ---------------------------------------------------------------------------

def test_run_batch_pipeline_passes_records(isolated_dirs, monkeypatch):
    cfg = Config.load()
    reg = default_registry(cfg)
    root = isolated_dirs
    recs = [_make_record(root, "R1"), _make_record(root, "R2")]

    captured = {}

    def fake_run(self, record, ctx):
        captured["records"] = ctx.records
        captured["settings"] = ctx.settings
        return PluginResult(status="ok", duration=0.1)

    # preflight probes real GPU tooling/conda envs; this test fakes the
    # plugin run and only covers batch record passing.
    monkeypatch.setattr(PluginRunner, "preflight", lambda self, plugin, ctx: None)
    monkeypatch.setattr(PpiChainPlugin, "run", fake_run)
    result = pipelines_mod.run_batch_pipeline(
        "pipeline1", recs, cfg, HttpClient(cfg), reg, batch_id="batch_x"
    )
    assert result.status == "ok"
    assert [r.record_id for r in captured["records"]] == ["R1", "R2"]
    assert captured["settings"]["batch_id"] == "batch_x"
    # all records saved after the run
    for rid in ("R1", "R2"):
        assert (cfg.cache_dir / "records" / rid / "record.json").exists()


def test_run_batch_pipeline_rejects_non_batch(isolated_dirs, monkeypatch):
    cfg = Config.load()
    reg = default_registry(cfg)
    rec = _make_record(isolated_dirs, "R1")
    monkeypatch.setattr(
        pipelines_mod, "load_pipeline",
        lambda name, config: {"name": name, "batch": False,
                              "steps": [{"plugin": "ppi_chain"}]},
    )
    with pytest.raises(pipelines_mod.PipelineError, match="not a batch pipeline"):
        pipelines_mod.run_batch_pipeline("x", [rec], cfg, HttpClient(cfg), reg, batch_id="b")


# ---------------------------------------------------------------------------
# 5. CLI run <pipeline> <batch_id>
# ---------------------------------------------------------------------------

def _write_batch(root: Path, batch_id: str, record_ids: list[str]) -> None:
    d = root / "cache" / "records" / "batches"
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{batch_id}.json").write_text(json.dumps({
        "batch_id": batch_id,
        "query": "562",
        "query_type": "organism",
        "organism": None,
        "created_at": "2026-10-05T00:00:00Z",
        "record_ids": record_ids,
    }))


def test_cli_run_batch_dispatch(isolated_dirs, monkeypatch):
    root = isolated_dirs
    _make_record(root, "R1")
    _make_record(root, "R2")
    _write_batch(root, "batch_test", ["R1", "R2"])

    # preflight probes real GPU tooling; this test fakes the plugin run and
    # only covers CLI batch dispatch.
    monkeypatch.setattr(PluginRunner, "preflight", lambda self, plugin, ctx: None)
    monkeypatch.setattr(
        PpiChainPlugin, "run",
        lambda self, record, ctx: PluginResult(status="ok", duration=0.1),
    )
    res = runner.invoke(app, ["run", "pipeline1", "batch_test"])
    assert res.exit_code == 0, res.output


def test_cli_run_unknown_batch_fails(isolated_dirs):
    res = runner.invoke(app, ["run", "pipeline1", "no_such_batch"])
    assert res.exit_code == 1
    assert "no batch" in res.output


def test_cli_run_batch_missing_records_fails(isolated_dirs):
    root = isolated_dirs
    _make_record(root, "R1")
    _write_batch(root, "batch_test", ["R1", "R_MISSING"])
    res = runner.invoke(app, ["run", "pipeline1", "batch_test"])
    assert res.exit_code == 1
    assert "missing cached records" in res.output


# ---------------------------------------------------------------------------
# 6. ppi_batch.py --dry_run (no model, no GPU)
# ---------------------------------------------------------------------------

def test_ppi_batch_dry_run(tmp_path):
    pairs = [
        {"a": "A1", "b": "A2", "seq_a": SEQ, "seq_b": "MKTV"},
        {"a": "A1", "b": "A3", "seq_a": SEQ, "seq_b": "MKT"},
    ]
    pairs_path = tmp_path / "pairs.json"
    pairs_path.write_text(json.dumps(pairs))
    outdir = tmp_path / "out"

    proc = subprocess.run(
        [sys.executable, str(PPLM_BATCH_SCRIPT), "score",
         str(pairs_path), str(outdir), "--dry_run"],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    scores = json.loads((outdir / "ppi_scores.json").read_text())
    assert scores == [
        {"a": "A1", "b": "A2", "score": 0.5},
        {"a": "A1", "b": "A3", "score": 0.5},
    ]


def test_ppi_batch_dry_run_empty(tmp_path):
    pairs_path = tmp_path / "pairs.json"
    pairs_path.write_text("[]")
    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(PPLM_BATCH_SCRIPT), "score",
         str(pairs_path), str(outdir), "--dry_run"],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert json.loads((outdir / "ppi_scores.json").read_text()) == []


# ---------------------------------------------------------------------------
# 7. haddock3 wrapper: contact txt -> TBL (fake haddock3 binary)
# ---------------------------------------------------------------------------

def test_haddock3_wrapper_contact_to_tbl(tmp_path, monkeypatch):
    # fake haddock3 executable: parse run_dir from workflow.cfg, write models
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "haddock3"
    fake.write_text(
        "#!/bin/sh\n"
        'cfg="$1"\n'
        'run_dir=$(sed -n \'s/^run_dir = "\\(.*\\)"/\\1/p\' "$cfg" | head -1)\n'
        'mkdir -p "$run_dir/seletopclusts"\n'
        'for m in 1 2; do\n'
        '  printf "ATOM      1  N   A   1\\nEND\\n" > "$run_dir/seletopclusts/cluster_${m}_model_1.pdb"\n'
        'done\n'
        'echo "fake haddock3 done"\n'
    )
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ["PATH"])

    # receptor chain A; ligand also chain A (forces the wrapper's relabel to B)
    # Proper PDB column layout: chain id in column 22 (the wrapper/orchestrator
    # read line[21]); a malformed line puts the chain in the resName column.
    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA A   1\nEND\n")

    contact = tmp_path / "contact.pred_contact.txt"
    contact.write_text(
        "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
        "1         123:A     CA        45:B      CA        0.98                 \n"
        "2         10:A      CA        50:B      CA        0.4                  \n"
    )

    settings = {
        "ncores": 2, "sampling": 10, "nemsteps": 5, "kncs": 1.0,
        "seed": 1,
        "top_clusters": 5, "top_models": 2,
        "contact_prob_cutoff": 0.5, "max_restraints": 10,
    }
    values = {"inputs": {}, "input_paths": {}, "settings": settings}
    rendered = adapter_mod.render_template(HADDOCK3_WRAPPER_TPL.read_text(), values, {}, "test")
    wrapper = tmp_path / "haddock3_wrapper.py"
    wrapper.write_text(rendered)

    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir), str(contact)],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout

    # TBL uses the FINAL chain ids (ligand relabelled A -> B)
    tbl = outdir / "contact_restraints.tbl"
    assert tbl.exists()
    text = tbl.read_text()
    assert "123:A CA" in text
    assert "45:B CA" in text
    assert "10:A CA" not in text  # prob 0.4 < cutoff 0.5
    # workflow carries the ambig_fname
    wf = (outdir / "workflow.cfg").read_text()
    assert "ambig_fname" in wf
    assert str(tbl) in wf


def test_haddock3_wrapper_no_restraints(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "haddock3"
    fake.write_text(
        "#!/bin/sh\n"
        'cfg="$1"\n'
        'run_dir=$(sed -n \'s/^run_dir = "\\(.*\\)"/\\1/p\' "$cfg" | head -1)\n'
        'mkdir -p "$run_dir/seletopclusts"\n'
        'printf "ATOM      1  N   A   1\\nEND\\n" > "$run_dir/seletopclusts/cluster_1_model_1.pdb"\n'
    )
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ["PATH"])

    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA B   1\nEND\n")

    settings = {
        "ncores": 2, "sampling": 10, "nemsteps": 5, "kncs": 1.0,
        "seed": 1,
        "top_clusters": 5, "top_models": 2,
        "contact_prob_cutoff": 0.5, "max_restraints": 10,
    }
    values = {"inputs": {}, "input_paths": {}, "settings": settings}
    rendered = adapter_mod.render_template(HADDOCK3_WRAPPER_TPL.read_text(), values, {}, "test")
    wrapper = tmp_path / "haddock3_wrapper.py"
    wrapper.write_text(rendered)

    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir), ""],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    # blind docking: no TBL, no ambig_fname
    assert not (outdir / "contact_restraints.tbl").exists()
    wf = (outdir / "workflow.cfg").read_text()
    assert "ambig_fname" not in wf


def test_haddock3_wrapper_contacts_below_cutoff(tmp_path, monkeypatch):
    # A contact txt is given but NO contact passes the probability cutoff:
    # the wrapper must dock blind (no TBL file, no ambig_fname) instead of
    # pointing gdock at an empty restraint file.
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "haddock3"
    fake.write_text(
        "#!/bin/sh\n"
        'cfg="$1"\n'
        'run_dir=$(sed -n \'s/^run_dir = "\\(.*\\)"/\\1/p\' "$cfg" | head -1)\n'
        'mkdir -p "$run_dir/seletopclusts"\n'
        'printf "ATOM      1  N   A   1\\nEND\\n" > "$run_dir/seletopclusts/cluster_1_model_1.pdb"\n'
    )
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ["PATH"])

    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA B   1\nEND\n")

    contact = tmp_path / "contact.pred_contact.txt"
    contact.write_text(
        "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
        "1         123:A     TYR       45:B      LEU       0.107                \n"
        "2         10:A      ARG       50:B      LYS       0.09                 \n"
    )

    settings = {
        "ncores": 2, "sampling": 10, "nemsteps": 5, "kncs": 1.0,
        "seed": 1,
        "top_clusters": 5, "top_models": 2,
        "contact_prob_cutoff": 0.5, "max_restraints": 10,
    }
    values = {"inputs": {}, "input_paths": {}, "settings": settings}
    rendered = adapter_mod.render_template(HADDOCK3_WRAPPER_TPL.read_text(), values, {}, "test")
    wrapper = tmp_path / "haddock3_wrapper.py"
    wrapper.write_text(rendered)

    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir), str(contact)],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    # below-cutoff contacts -> blind docking: no TBL, no ambig_fname
    assert not (outdir / "contact_restraints.tbl").exists()
    wf = (outdir / "workflow.cfg").read_text()
    assert "ambig_fname" not in wf
    assert "blind docking" in proc.stdout


def test_haddock3_wrapper_no_contacts_diagnosis(tmp_path, monkeypatch):
    # haddock3 fails because NO docked structure has intermolecular contacts
    # (prodigyprotein 0/N, all-None tsv; clustfcc crashes on the Nones).
    # The wrapper must report that clearly, not just "exited with code 1".
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "haddock3"
    fake.write_text(
        "#!/bin/sh\n"
        'cfg="$1"\n'
        'run_dir=$(sed -n \'s/^run_dir = "\\(.*\\)"/\\1/p\' "$cfg" | head -1)\n'
        'mkdir -p "$run_dir/4_prodigyprotein"\n'
        '{ printf "structure\\toriginal_name\\tmd5\\tscore\\n"; '
        'printf "mdref_1.pdb\\temref_1.pdb\\tNone\\tNone\\n"; '
        'printf "mdref_2.pdb\\temref_2.pdb\\tNone\\tNone\\n"; '
        '} > "$run_dir/4_prodigyprotein/prodigyprotein.tsv"\n'
        'exit 1\n'
    )
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ["PATH"])

    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA B   1\nEND\n")

    settings = {
        "ncores": 2, "sampling": 10, "nemsteps": 5, "kncs": 1.0,
        "seed": 1,
        "top_clusters": 5, "top_models": 2,
        "contact_prob_cutoff": 0.5, "max_restraints": 10,
    }
    values = {"inputs": {}, "input_paths": {}, "settings": settings}
    rendered = adapter_mod.render_template(HADDOCK3_WRAPPER_TPL.read_text(), values, {}, "test")
    wrapper = tmp_path / "haddock3_wrapper.py"
    wrapper.write_text(rendered)

    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir), ""],
        capture_output=True, text=True,
    )
    assert proc.returncode == 1
    assert "no intermolecular contacts" in proc.stderr
    assert "2" in proc.stderr  # 2 docked structures


# ---------------------------------------------------------------------------
# 8. ppi_chain orchestrator (faked subprocesses)
# ---------------------------------------------------------------------------

def _fake_run_cmd(self, ctx, cmd, label, env=None, log_path=None,
                  timeout=None):
    """Stand-in for the orchestrator's subprocess runner."""
    cmd_str = " ".join(cmd)
    if "ppi_batch.py" in cmd_str:
        i = cmd.index("score")
        pairs = json.loads(Path(cmd[i + 1]).read_text())
        ppi_dir = Path(cmd[i + 2])
        ppi_dir.mkdir(parents=True, exist_ok=True)
        # deterministic fake scores: even index -> 0.9 (kept), odd -> 0.1
        scores = [
            {"a": p["a"], "b": p["b"], "score": 0.9 if i % 2 == 0 else 0.1}
            for i, p in enumerate(pairs)
        ]
        (ppi_dir / "ppi_scores.json").write_text(json.dumps(scores))
    elif "run_pplm-contact.py" in cmd_str:
        # NOTE: must be tested before "boltz" — the monomer PDB paths in this
        # cmd contain "boltz_monomer_*" directory names.
        out_dir = Path(cmd[cmd.index("--n_cpu") - 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / f"{out_dir.name}.pred_contact.txt").write_text(
            "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
            "1         123:A     CA        45:B      CA        0.98                 \n"
        )
    elif "boltz" in cmd_str:
        yaml_path = Path(cmd[cmd.index("predict") + 1])
        out_dir = Path(cmd[cmd.index("--out_dir") + 1])
        n_chains = yaml_path.read_text().count("- protein:")
        chains = "AB"[:n_chains]
        # mirror the real boltz layout:
        # <out_dir>/boltz_results_<stem>/predictions/<stem>/<stem>_model_<rank>.pdb
        pred = out_dir / "boltz_results_protein" / "predictions" / "protein"
        pred.mkdir(parents=True, exist_ok=True)
        # proper PDB layout: chain id in column 22 (line[21])
        atoms = "".join(
            f"ATOM      {i + 1}  N   ALA {c}   1\n" for i, c in enumerate(chains)
        )
        (pred / "protein_model_0.pdb").write_text(atoms + "END\n")
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(f"command: {cmd_str}\nexit: 0\n")
    return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")


def _fake_run_step(plugin, record, config, workdir, inputs=None, settings=None,
                   user_settings=None, upstream=None, overrides=None, context="",
                   extra_env=None, config_path=None):
    """Stand-in for adapter.run_step (boltz2 / pplm / haddock3).

    boltz2: writes the top model PDB with one chain per ``- protein:`` in the
    orchestrator's protein.yaml (so dimers split into A+B). Flat layout
    (--out_dir = workdir).
    pplm:   writes the contact txt (flat layout, output_folder = workdir).
    haddock3: writes fake ranked models.
    """
    workdir = Path(workdir)
    name = getattr(plugin, "name", "")
    if name == "boltz2":
        yaml_path = workdir / "protein.yaml"
        n_chains = (yaml_path.read_text().count("- protein:")
                    if yaml_path.exists() else 1)
        chains = "AB"[:n_chains]
        pred = workdir / "boltz_results_protein" / "predictions" / "protein"
        pred.mkdir(parents=True, exist_ok=True)
        atoms = "".join(
            f"ATOM      {i + 1}  N   ALA {c}   1\n" for i, c in enumerate(chains)
        )
        (pred / "protein_model_0.pdb").write_text(atoms + "END\n")
        return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                "error": None, "command": "boltz predict (fake)"}
    if name == "pplm":
        (workdir / f"{workdir.name}.pred_contact.txt").write_text(
            "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
            "1         123:A     CA        45:B      CA        0.98                 \n"
        )
        return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                "error": None, "command": "run_pplm-contact.py (fake)"}
    h3_dir = workdir / "output" / "haddock3_run"
    (h3_dir / "seletopclusts").mkdir(parents=True, exist_ok=True)
    for m in (1, 2):
        (h3_dir / "seletopclusts" / f"cluster_{m}_model_1.pdb").write_text(
            "ATOM      1  N   A   1\nEND\n")
    (h3_dir / "log").write_text("fake haddock3 log\n")
    return {"status": "ok", "inputs": inputs or {}, "outputs": {}, "error": None}


def test_ppi_chain_orchestrator_faked(isolated_dirs, monkeypatch):
    cfg = Config.load()
    root = isolated_dirs
    recs = [_make_record(root, "R1"), _make_record(root, "R2"), _make_record(root, "R3")]
    ctx = PluginContext(
        cfg, HttpClient(cfg), record=recs[0], records=recs,
        settings={"batch_id": "batch_test", "ppi_threshold": 0.8},
    )
    boltz_envs: list[dict | None] = []
    contact_inputs: list[dict] = []
    contact_envs: list[dict | None] = []

    def capturing_run_step(plugin, record, config, workdir, inputs=None,
                           settings=None, user_settings=None, upstream=None,
                           overrides=None, context="", extra_env=None,
                           config_path=None):
        name = getattr(plugin, "name", "")
        if name == "boltz2":
            boltz_envs.append(extra_env)
        elif name == "pplm":
            contact_inputs.append(inputs or {})
            contact_envs.append(extra_env)
        return _fake_run_step(plugin, record, config, workdir, inputs,
                              settings, user_settings, upstream, overrides,
                              context, extra_env, config_path)

    monkeypatch.setattr(PpiChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", capturing_run_step)

    result = PpiChainPlugin().run(recs[0], ctx)
    assert result.status == "ok", result.error

    # every boltz run is pinned to a GPU via CUDA_VISIBLE_DEVICES (extra_env)
    assert len(boltz_envs) == 6  # 2 kept pairs x (monA, monB, dimer)
    for e in boltz_envs:
        assert e is not None and "CUDA_VISIBLE_DEVICES" in e

    # one contact call per kept pair; the adapter materializes the two
    # monomer PDBs under DISTINCT stems (monA/monB), so run_pplm-contact
    # (which derives every workspace filename from the PDB stem) cannot
    # let monomer B's files overwrite monomer A's or pair B with itself.
    assert len(contact_inputs) == 2
    for inp in contact_inputs:
        assert "monA" in inp and "monB" in inp

    # contact stage defaults to CPU: the PPLM-Contact forward peaks at
    # ~30 GiB on GPU, which shared GPUs cannot reliably free.
    # CUDA_VISIBLE_DEVICES="" makes torch.cuda.is_available() False, so
    # run_pplm-contact.py falls back to device="cpu".
    assert len(contact_envs) == 2
    for e in contact_envs:
        assert e is not None and e.get("CUDA_VISIBLE_DEVICES") == ""

    # 3 pairs: (R1,R2)=0.9 kept, (R1,R3)=0.1 dropped, (R2,R3)=0.9 kept
    export_root = cfg.exports_dir / "batch_test" / "pipeline1"
    manifest = json.loads((export_root / "manifest.json").read_text())
    assert manifest["n_pairs"] == 3
    assert len(manifest["kept_pairs"]) == 2
    kept_ids = {f"{k['a']}__{k['b']}" for k in manifest["kept_pairs"]}
    assert kept_ids == {"R1__R2", "R2__R3"}

    assert (export_root / "ppi_scores.csv").exists()
    assert (export_root / "summary.md").exists()
    for pid in kept_ids:
        pd = export_root / "pairs" / pid
        assert (pd / "monomer_a.pdb").exists()
        assert (pd / "monomer_b.pdb").exists()
        assert (pd / "dimer.pdb").exists()
        assert (pd / "pplm_contacts.txt").exists()
        assert (pd / "haddock3_monomers" / "cluster_1_model_1.pdb").exists()
        assert (pd / "haddock3_dimer" / "cluster_1_model_1.pdb").exists()

    # provenance on the anchor + both records of each kept pair
    assert any(p.source == "ppi_scan" for p in recs[0].provenance)
    for rec in recs:
        assert any(p.source == "ppi_chain" for p in rec.provenance)


def test_ppi_chain_no_kept_pairs(isolated_dirs, monkeypatch):
    cfg = Config.load()
    root = isolated_dirs
    recs = [_make_record(root, "R1"), _make_record(root, "R2")]
    ctx = PluginContext(
        cfg, HttpClient(cfg), record=recs[0], records=recs,
        settings={"batch_id": "batch_test", "ppi_threshold": 0.99},
    )

    def no_hits(self, ctx_, cmd, label, env=None, log_path=None,
                timeout=None):
        cmd_str = " ".join(cmd)
        if "ppi_batch.py" in cmd_str:
            i = cmd.index("score")
            ppi_dir = Path(cmd[i + 2])
            ppi_dir.mkdir(parents=True, exist_ok=True)
            pairs = json.loads(Path(cmd[i + 1]).read_text())
            scores = [{"a": p["a"], "b": p["b"], "score": 0.1} for p in pairs]
            (ppi_dir / "ppi_scores.json").write_text(json.dumps(scores))
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(PpiChainPlugin, "_run_cmd", no_hits)
    result = PpiChainPlugin().run(recs[0], ctx)
    assert result.status == "ok"
    assert result.data["n_kept_pairs"] == 0
    export_root = cfg.exports_dir / "batch_test" / "pipeline1"
    manifest = json.loads((export_root / "manifest.json").read_text())
    assert manifest["kept_pairs"] == []
    assert (export_root / "ppi_scores.csv").exists()


def test_ppi_chain_pair_failure_isolated(isolated_dirs, monkeypatch):
    """One failing pair must not sink the whole run."""
    cfg = Config.load()
    root = isolated_dirs
    recs = [_make_record(root, "R1"), _make_record(root, "R2"), _make_record(root, "R3")]
    ctx = PluginContext(
        cfg, HttpClient(cfg), record=recs[0], records=recs,
        settings={"batch_id": "batch_test", "ppi_threshold": 0.8},
    )
    monkeypatch.setattr(PpiChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    # make the first kept pair's boltz monomer A fail
    real_boltz = PpiChainPlugin._boltz

    def flaky_boltz(self, ctx_, seq, out_dir, settings, label, log_path=None,
                    invalidate=()):
        if "R1" in label:
            raise RuntimeError("boltz OOM (simulated)")
        return real_boltz(self, ctx_, seq, out_dir, settings, label,
                          log_path=log_path, invalidate=invalidate)

    monkeypatch.setattr(PpiChainPlugin, "_boltz", flaky_boltz)
    result = PpiChainPlugin().run(recs[0], ctx)
    assert result.status == "ok", result.error
    assert result.data["n_pairs_ok"] == 1
    assert result.data["n_pairs_failed"] == 1

    export_root = cfg.exports_dir / "batch_test" / "pipeline1"
    manifest = json.loads((export_root / "manifest.json").read_text())
    failed = [p for p in manifest["pair_results"] if p["status"] == "error"]
    assert len(failed) == 1
    assert "R1__R2" == failed[0]["pair"]
    assert "OOM" in failed[0]["error"]


def test_ppi_chain_per_stage_logs(isolated_dirs, monkeypatch):
    """Per-stage logs land in logs/<pair>/<stage>.log (2.3), matching the
    other two orchestrators."""
    cfg = Config.load()
    root = isolated_dirs
    recs = [_make_record(root, "R1"), _make_record(root, "R2")]
    ctx = PluginContext(
        cfg, HttpClient(cfg), record=recs[0], records=recs,
        settings={"batch_id": "batch_test", "ppi_threshold": 0.8},
    )
    monkeypatch.setattr(PpiChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    result = PpiChainPlugin().run(recs[0], ctx)
    assert result.status == "ok", result.error

    work_root = cfg.cache_dir / "work" / "batch_batch_test" / "pipeline1"
    logs_root = work_root / "logs"
    # batch-level PPI scan log
    assert (logs_root / "ppi_scan.log").exists()
    # per-pair stage logs
    logs = logs_root / "R1__R2"
    for stage in ("boltz_monomer_a.log", "boltz_monomer_b.log",
                  "boltz_dimer.log", "contact.log",
                  "haddock3_monomers.log", "haddock3_dimer.log"):
        assert (logs / stage).exists(), f"missing {stage}"


def test_ppi_chain_boltz_dimer_shared_msa(isolated_dirs, monkeypatch, tmp_path):
    """The dimer uses cached MSAs only when BOTH chains have them (the
    chains must share the same msa value); otherwise both are empty (1.5)."""
    cfg = Config.load()
    root = isolated_dirs
    recs = [_make_record(root, "R1"), _make_record(root, "R2", "KLMNPQRST")]
    ctx = PluginContext(cfg, HttpClient(cfg), record=recs[0], records=recs,
                        settings={"batch_id": "batch_test"})
    settings = {**PpiChainPlugin.DEFAULTS, **ctx.settings}

    yamls: list[str] = []

    def boltz_run_step(plugin, record, config, workdir, inputs=None,
                       settings=None, user_settings=None, upstream=None,
                       overrides=None, context="", extra_env=None,
                       config_path=None):
        workdir = Path(workdir)
        yaml_path = workdir / "protein.yaml"
        yamls.append(yaml_path.read_text())
        pred = workdir / "boltz_results_protein" / "predictions" / "protein"
        pred.mkdir(parents=True, exist_ok=True)
        (pred / "protein_model_0.pdb").write_text(
            "ATOM      1  N   ALA A   1\nATOM      2  N   ALA B   1\nEND\n")
        return {"status": "ok", "inputs": inputs or {}, "outputs": {},
                "error": None, "command": "boltz predict (fake)"}

    monkeypatch.setattr(adapter_mod, "run_step", boltz_run_step)
    plugin = PpiChainPlugin()
    seq_a, seq_b = recs[0].sequence.seq, recs[1].sequence.seq

    # 1. no cached MSAs -> both chains msa: empty
    out1 = tmp_path / "dimer1"
    model, source, recomputed = plugin._boltz_dimer(
        ctx, seq_a, seq_b, out1, settings, "dimer1")
    assert (source, recomputed) == ("empty", False)
    assert yamls[-1].count("msa: empty") == 2

    # 2. only chain A cached -> both chains still msa: empty
    key_a = msa_cache_mod.msa_key(seq_a, msa_cache_mod.DEFAULT_UNIREF30_PREFIX)
    seed = tmp_path / "seed_a.a3m"
    seed.write_text(">q\nACDE\n")
    msa_cache_mod.store_msa(cfg.cache_dir, key_a, seed)
    out2 = tmp_path / "dimer2"
    model, source, recomputed = plugin._boltz_dimer(
        ctx, seq_a, seq_b, out2, settings, "dimer2")
    assert (source, recomputed) == ("empty", False)
    assert yamls[-1].count("msa: empty") == 2

    # 3. both chains cached -> both msa: <path>
    key_b = msa_cache_mod.msa_key(seq_b, msa_cache_mod.DEFAULT_UNIREF30_PREFIX)
    seed_b = tmp_path / "seed_b.a3m"
    seed_b.write_text(">q\nACDE\n")
    msa_cache_mod.store_msa(cfg.cache_dir, key_b, seed_b)
    out3 = tmp_path / "dimer3"
    model, source, recomputed = plugin._boltz_dimer(
        ctx, seq_a, seq_b, out3, settings, "dimer3")
    assert (source, recomputed) == ("cache", False)
    assert yamls[-1].count("msa: empty") == 0
    assert yamls[-1].count("msa: \"") == 2
    assert json.loads((out3 / "msa_source.json").read_text()) == {"msa": "cache"}


def test_ppi_chain_pick_gpu_explicit():
    assert PpiChainPlugin._pick_gpu({"boltz_gpu": 1}) == 1
    assert PpiChainPlugin._pick_gpu({"boltz_gpu": "2"}) == 2


def test_ppi_chain_pick_gpu_auto(monkeypatch):
    def fake_run(cmd, **kwargs):
        assert cmd[0] == "nvidia-smi"
        return subprocess.CompletedProcess(cmd, 0, stdout="0, 1000\n1, 50000\n", stderr="")
    monkeypatch.setattr(subprocess, "run", fake_run)
    assert PpiChainPlugin._pick_gpu({}) == 1


def test_ppi_chain_pick_gpu_auto_fallback(monkeypatch):
    def fail_run(cmd, **kwargs):
        raise FileNotFoundError("nvidia-smi not found")
    monkeypatch.setattr(subprocess, "run", fail_run)
    assert PpiChainPlugin._pick_gpu({}) == 0
