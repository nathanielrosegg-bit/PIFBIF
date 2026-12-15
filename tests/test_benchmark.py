"""pipeline_benchmark tests (offline).

Covers the benchmark pipeline added for the PIFBIF benchmark run:

* ``pifbif/benchmark.py`` — BM5 selection (stratified by i-RMSD), DFVF
  parsing, effector pair selection, batch manifest writing
* CLI ``benchmark-gather``
* ``benchmark_chain`` orchestrator — BM5 track (contact + 3 docking
  conditions + caprieval scoring + contact F1) and effector track
  (PPI scan + BOLTZ2 + contact + docking) with faked subprocesses
* haddock3 wrapper — caprieval block (reference) and oracle TBL
  (restraints_tbl) rendering

All tests run offline: no conda envs, GPUs, or network.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
from typer.testing import CliRunner

import pifbif.adapter as adapter_mod
import pifbif.benchmark as benchmark_mod
import pifbif.msa_cache as msa_cache_mod
import pifbif.pipelines as pipelines_mod
import pifbif.reuse as reuse
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.plugins import default_registry
from pifbif.plugins.base import PluginContext
from pifbif.plugins.benchmark_chain import BenchmarkChainPlugin

runner = CliRunner()

HADDOCK3_WRAPPER_TPL = (
    Path(adapter_mod.__file__).resolve().parent
    / "plugins" / "haddock3" / "templates" / "haddock3_wrapper.py.tmpl"
)


@pytest.fixture
def isolated_dirs(tmp_path, monkeypatch):
    """Point cache/ and exports/ at a temp dir (AGENTS.md: no temp files elsewhere)."""
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(tmp_path / "exports"))
    return tmp_path


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _make_bm5(haddock_ready: Path, pdbs: dict[str, float]) -> None:
    """Create a fake HADDOCK-ready dir: {pdb: i_rmsd} with all required files."""
    haddock_ready.mkdir(parents=True, exist_ok=True)
    lines = []
    for pdb, irmsd in pdbs.items():
        d = haddock_ready / pdb
        (d / "ana_scripts").mkdir(parents=True, exist_ok=True)
        for name in (f"{pdb}_r_u.pdb", f"{pdb}_l_u.pdb", f"{pdb}_target.pdb"):
            (d / name).write_text("ATOM      1  N   ALA A   1\nEND\n")
        (d / f"{pdb}_ambig.tbl").write_text("assign ( resid 1 and segid A)\n")
        (d / "ana_scripts" / "target.contacts5").write_text(
            "69 A CB 76 B NE 4.79\n70 A CB 77 B CB 4.50\n"
        )
        lines.append(f"{pdb}/ana_script/target-unbound.pdb {irmsd}")
    (haddock_ready / "i-RMSD.dat").write_text("\n".join(lines) + "\n")


def _make_dfvf(path: Path, entries: list[tuple[str, str, int]]) -> None:
    """Write a fake DFVF list: [(uniprot, organism, length), ...]."""
    chunks = []
    for uniprot, org, length in entries:
        chunks.append(
            f"UniProtID: \t\t{uniprot}\n"
            f"Gene Symbol: \t\t{uniprot}\n"
            f"Protein Length: \t{length}\n"
            f"Organism: \t\t{org}\n"
            f"Taxonomy ID: \t\t5610\n"
            f"Disease-Host: \t\tplants\n"
            f"Protein Sequence: \t\t{'A' * length}\n"
            "\n"
        )
    path.write_text("".join(chunks))


def _make_bm5_record(root: Path, record_id: str, files: dict) -> ProteinRecord:
    rec = ProteinRecord(record_id=record_id, query=Query(type="gene", value=record_id))
    rec.flags["benchmark"] = {"track": "bm5", **files}
    d = root / "cache" / "records" / record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    return rec


def _make_effector_record(root: Path, record_id: str) -> ProteinRecord:
    rec = ProteinRecord(record_id=record_id, query=Query(type="gene", value=record_id))
    rec.flags["benchmark"] = {
        "track": "effector", "organism": "Botrytis cinerea",
        "a": {"name": "E1", "uniprot": "Q11111", "organism": "Botrytis cinerea",
              "sequence": "MKTAYIAK", "length": 8},
        "b": {"name": "E2", "uniprot": "Q22222", "organism": "Botrytis cinerea",
              "sequence": "MKTAYIAK", "length": 8},
    }
    d = root / "cache" / "records" / record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    return rec


def _fake_run_cmd(self, ctx, cmd, label, env=None, log_path=None,
                  timeout=None):
    """Stand-in for the orchestrator's subprocess runner."""
    cmd_str = " ".join(cmd)
    if "ppi_batch.py" in cmd_str:
        i = cmd.index("score")
        pairs = json.loads(Path(cmd[i + 1]).read_text())
        ppi_dir = Path(cmd[i + 2])
        ppi_dir.mkdir(parents=True, exist_ok=True)
        scores = [{"a": p["a"], "b": p["b"], "score": 0.9} for p in pairs]
        (ppi_dir / "ppi_scores.json").write_text(json.dumps(scores))
    elif "run_pplm-contact.py" in cmd_str:
        # NOTE: must be tested before "boltz" — the monomer PDB paths in this
        # cmd contain "boltz_monomer_*" directory names.
        out_dir = Path(cmd[cmd.index("--n_cpu") - 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / f"{out_dir.name}.pred_contact.txt").write_text(
            "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
            "1         69:A      ALA       76:B      ASN       0.9                  \n"
            "2         12:A      GLY       20:B      VAL       0.5                  \n"
            "3         70:A      ALA       77:B      ALA       0.4                  \n"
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
    haddock3: writes fake models + log, and capri_ss.tsv (real column names)
    when a reference was requested.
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
            "2         12:A      GLY       20:B      VAL       0.5                  \n"
            "3         70:A      ALA       77:B      ALA       0.4                  \n"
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
    if inputs and inputs.get("reference"):
        (run_dir / "caprieval").mkdir(parents=True, exist_ok=True)
        (run_dir / "caprieval" / "capri_ss.tsv").write_text(
            "model\tmd5\tcaprieval_rank\tscore\tirmsd\tfnat\tlrmsd\tirlrmsd"
            "\tdockq\trmsd\tcluster_id\tcluster_ranking\tmodel-cluster_ranking\n"
            "1\tabc\t1\t100.0\t5.0\t0.8\t8.0\t6.0\t0.6\t10.0\t1\t1\t1\n"
            "2\tdef\t2\t90.0\t15.0\t0.3\t20.0\t18.0\t0.1\t25.0\t2\t2\t1\n"
        )
    return {"status": "ok", "inputs": inputs or {}, "outputs": {}, "error": None}


def _fake_haddock3_binary(tmp_path: Path, monkeypatch) -> None:
    """Fake haddock3 executable: writes models; writes capri_ss.tsv iff the
    workflow contains a [caprieval] section."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir(exist_ok=True)
    fake = bin_dir / "haddock3"
    fake.write_text(
        "#!/bin/sh\n"
        'cfg="$1"\n'
        'run_dir=$(sed -n \'s/^run_dir = "\\(.*\\)"/\\1/p\' "$cfg" | head -1)\n'
        'mkdir -p "$run_dir/seletopclusts" "$run_dir/caprieval"\n'
        'printf "ATOM      1  N   A   1\\nEND\\n" > "$run_dir/seletopclusts/cluster_1_model_1.pdb"\n'
        'if grep -q "^\\[caprieval\\]" "$cfg"; then\n'
        '  printf "model\\tdockq\\n1\\t0.6\\n" > "$run_dir/caprieval/capri_ss.tsv"\n'
        'fi\n'
        'echo "fake haddock3 done"\n'
    )
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep + os.environ["PATH"])


def _render_wrapper(tmp_path: Path, seed: int = 1) -> Path:
    settings = {
        "ncores": 2, "sampling": 10, "nemsteps": 5, "kncs": 1.0,
        "seed": seed,
        "top_clusters": 5, "top_models": 2,
        "contact_prob_cutoff": 0.5, "max_restraints": 10,
    }
    values = {"inputs": {}, "input_paths": {}, "settings": settings}
    rendered = adapter_mod.render_template(HADDOCK3_WRAPPER_TPL.read_text(),
                                           values, {}, "test")
    wrapper = tmp_path / "haddock3_wrapper.py"
    wrapper.write_text(rendered)
    return wrapper


# ---------------------------------------------------------------------------
# 1. BM5 selection
# ---------------------------------------------------------------------------

def test_select_bm5_systematic(tmp_path):
    haddock_ready = tmp_path / "HADDOCK-ready"
    _make_bm5(haddock_ready, {f"P{i:03d}": float(i) for i in range(1, 26)})
    sel = benchmark_mod.select_bm5(haddock_ready, n=5)
    assert len(sel) == 5
    # evenly spaced across the i-RMSD difficulty range (easy -> hard)
    assert [e["i_rmsd"] for e in sel] == [1.0, 7.0, 13.0, 19.0, 25.0]
    e0 = sel[0]
    assert e0["pdb"] == "P001"
    assert e0["receptor"].endswith("P001_r_u.pdb")
    assert e0["ligand"].endswith("P001_l_u.pdb")
    assert e0["reference"].endswith("P001_target.pdb")
    assert e0["ambig"].endswith("P001_ambig.tbl")
    assert e0["contacts5"].endswith("ana_scripts/target.contacts5")


def test_select_bm5_skips_incomplete(tmp_path):
    haddock_ready = tmp_path / "HADDOCK-ready"
    _make_bm5(haddock_ready, {"P001": 1.0, "P002": 2.0, "P003": 3.0})
    # P002 is missing its experimental contact list -> ineligible
    (haddock_ready / "P002" / "ana_scripts" / "target.contacts5").unlink()
    sel = benchmark_mod.select_bm5(haddock_ready, n=5)
    assert [e["pdb"] for e in sel] == ["P001", "P003"]


def test_select_bm5_all_when_fewer_than_n(tmp_path):
    haddock_ready = tmp_path / "HADDOCK-ready"
    _make_bm5(haddock_ready, {"P001": 1.0, "P002": 2.0})
    sel = benchmark_mod.select_bm5(haddock_ready, n=25)
    assert [e["pdb"] for e in sel] == ["P001", "P002"]


def test_select_bm5_skips_nonstandard_residues(tmp_path):
    """A complex whose unbound monomer carries a cofactor (GDP) is ineligible:
    HADDOCK3's prodigyprotein scorer rejects non-standard residues."""
    haddock_ready = tmp_path / "HADDOCK-ready"
    _make_bm5(haddock_ready, {"P001": 1.0, "P002": 2.0, "P003": 3.0})
    # P002's ligand monomer gains a GDP cofactor residue
    lig = haddock_ready / "P002" / "P002_l_u.pdb"
    lig.write_text(
        "ATOM      1  N   ALA B   1\n"
        "HETATM    2  P   GDP B 999\nEND\n"
    )
    sel = benchmark_mod.select_bm5(haddock_ready, n=5)
    assert [e["pdb"] for e in sel] == ["P001", "P003"]


def test_select_bm5_single(tmp_path):
    """n=1 must not raise ZeroDivisionError (regression: division by n-1)."""
    haddock_ready = tmp_path / "HADDOCK-ready"
    _make_bm5(haddock_ready, {f"P{i:03d}": float(i) for i in range(1, 26)})
    sel = benchmark_mod.select_bm5(haddock_ready, n=1)
    assert len(sel) == 1
    # single pick is the easiest complex (lowest i-RMSD)
    assert sel[0]["pdb"] == "P001"
    assert sel[0]["i_rmsd"] == 1.0


def test_bm5_nonstd_residues_detects_cofactors(tmp_path):
    haddock_ready = tmp_path / "HADDOCK-ready"
    _make_bm5(haddock_ready, {"P001": 1.0})
    # clean complex -> no non-standard residues
    assert benchmark_mod._bm5_nonstd_residues(haddock_ready, "P001") == set()
    # add an ATP cofactor to the receptor monomer
    rec = haddock_ready / "P001" / "P001_r_u.pdb"
    rec.write_text(
        "ATOM      1  N   ALA A   1\n"
        "HETATM    2  P   ATP A 999\nEND\n"
    )
    assert benchmark_mod._bm5_nonstd_residues(haddock_ready, "P001") == {"ATP"}


# ---------------------------------------------------------------------------
# 2. DFVF parsing + effector pair selection
# ---------------------------------------------------------------------------

def test_parse_dfvf(tmp_path):
    path = tmp_path / "plants.txt"
    _make_dfvf(path, [("Q11111", "Botrytis cinerea", 8),
                      ("Q22222", "Magnaporthe oryzae", 12)])
    effs = benchmark_mod.parse_dfvf({"plants": path})
    assert len(effs) == 2
    e0 = effs[0]
    assert e0["uniprot"] == "Q11111"
    assert e0["gene"] == "Q11111"
    assert e0["organism"] == "Botrytis cinerea"
    assert e0["taxon"] == "5610"
    assert e0["length"] == 8
    assert e0["sequence"] == "A" * 8
    assert e0["source"] == "plants"
    assert effs[1]["organism"] == "Magnaporthe oryzae"


def test_select_effector_pairs(tmp_path):
    def eff(uniprot, org, length, seq=None):
        return {"uniprot": uniprot, "gene": uniprot, "organism": org,
                "taxon": "1", "length": length,
                "sequence": seq or ("A" * length), "source": "plants"}
    effs = [
        eff("A1", "orgX", 100), eff("A2", "orgX", 110), eff("A3", "orgX", 120),
        eff("B1", "orgY", 90), eff("B2", "orgY", 95),
        eff("C1", "orgZ", 80),  # alone -> no pair
        eff("D1", "orgX", 40),  # too short
        eff("D2", "orgX", 500),  # too long
        eff("D3", "orgX", 100, "ACDEFGHIKLMNPQRSTVWYX"),  # non-standard AA
    ]
    pairs = benchmark_mod.select_effector_pairs(effs, n_pairs=4,
                                                min_len=50, max_len=400)
    # orgX: 3 valid -> 2 pairs (max per organism); orgY: 2 valid -> 1 pair
    assert len(pairs) == 3
    orgs = [p["organism"] for p in pairs]
    assert orgs.count("orgX") == 2
    assert orgs.count("orgY") == 1
    for p in pairs:
        assert p["a"]["organism"] == p["b"]["organism"] == p["organism"]
        assert p["a"]["uniprot"] != p["b"]["uniprot"]


def test_select_effector_pairs_respects_n(tmp_path):
    def eff(uniprot, org, length):
        return {"uniprot": uniprot, "gene": uniprot, "organism": org,
                "taxon": "1", "length": length, "sequence": "A" * length,
                "source": "plants"}
    effs = [eff(f"E{i}", "orgX", 100 + i) for i in range(10)]
    pairs = benchmark_mod.select_effector_pairs(effs, n_pairs=2)
    assert len(pairs) == 2


def test_select_effector_pairs_all(tmp_path):
    """n_pairs=None + per_org_cap=None -> every same-organism pair."""
    def eff(uniprot, org, length):
        return {"uniprot": uniprot, "gene": uniprot, "organism": org,
                "taxon": "1", "length": length, "sequence": "A" * length,
                "source": "plants"}
    effs = [eff(f"A{i}", "orgX", 100 + i) for i in range(4)]  # C(4,2) = 6
    effs += [eff(f"B{i}", "orgY", 90 + i) for i in range(2)]  # C(2,2) = 1
    pairs = benchmark_mod.select_effector_pairs(effs, n_pairs=None,
                                                per_org_cap=None)
    assert len(pairs) == 7
    orgs = [p["organism"] for p in pairs]
    assert orgs.count("orgX") == 6
    assert orgs.count("orgY") == 1
    # every pair is within one organism, no duplicates
    seen = set()
    for p in pairs:
        key = frozenset((p["a"]["uniprot"], p["b"]["uniprot"]))
        assert key not in seen
        seen.add(key)
        assert p["a"]["organism"] == p["b"]["organism"] == p["organism"]


# ---------------------------------------------------------------------------
# 3. manifest building
# ---------------------------------------------------------------------------

def test_build_manifest(isolated_dirs, monkeypatch, tmp_path):
    cfg = Config.load()
    haddock_ready = tmp_path / "datasets" / "BM5-clean" / "HADDOCK-ready"
    _make_bm5(haddock_ready, {"P001": 1.0, "P002": 2.0, "P003": 3.0})
    dfvf_dir = tmp_path / "datasets" / "DFVF"
    dfvf_dir.mkdir(parents=True)
    plants = dfvf_dir / "plants.txt"
    _make_dfvf(plants, [("Q11111", "Botrytis cinerea", 100),
                        ("Q22222", "Botrytis cinerea", 110)])
    monkeypatch.setattr(benchmark_mod, "ensure_bm5", lambda config: haddock_ready)
    monkeypatch.setattr(benchmark_mod, "ensure_dfvf",
                        lambda config: {"plants": plants})

    batch_id = benchmark_mod.build_manifest(cfg, n_bm5=2, n_effector_pairs=1)
    assert batch_id.startswith("benchmark_")

    manifest = json.loads(
        (cfg.cache_dir / "records" / "batches" / f"{batch_id}.json").read_text()
    )
    assert manifest["n_bm5"] == 2
    assert manifest["n_effector_pairs"] == 1
    assert len(manifest["record_ids"]) == 3
    bm5_ids = [r for r in manifest["record_ids"] if r.startswith("bm5_")]
    eff_ids = [r for r in manifest["record_ids"] if r.startswith("eff_")]
    assert len(bm5_ids) == 2 and len(eff_ids) == 1

    # records carry the benchmark metadata in flags
    rec = ProteinRecord.from_json(
        (cfg.cache_dir / "records" / bm5_ids[0] / "record.json").read_text()
    )
    bm = rec.flags["benchmark"]
    assert bm["track"] == "bm5"
    assert bm["pdb"] in ("P001", "P003")
    assert Path(bm["receptor"]).exists()
    eff_rec = ProteinRecord.from_json(
        (cfg.cache_dir / "records" / eff_ids[0] / "record.json").read_text()
    )
    e = eff_rec.flags["benchmark"]
    assert e["track"] == "effector"
    assert e["a"]["uniprot"] == "Q11111"
    assert e["b"]["uniprot"] == "Q22222"
    assert len(e["a"]["sequence"]) == 100


def test_build_manifest_eff_all(isolated_dirs, monkeypatch, tmp_path):
    """n_bm5=0 + n_effector_pairs=None + per_org_cap=None -> full-database batch."""
    cfg = Config.load()
    dfvf_dir = tmp_path / "datasets" / "DFVF"
    dfvf_dir.mkdir(parents=True)
    plants = dfvf_dir / "plants.txt"
    _make_dfvf(plants, [("Q11111", "Org A", 100), ("Q22222", "Org A", 110),
                        ("Q33333", "Org A", 120),
                        ("Q44444", "Org B", 90), ("Q55555", "Org B", 95)])

    def no_bm5(config):
        raise AssertionError("ensure_bm5 must not be called when n_bm5=0")

    monkeypatch.setattr(benchmark_mod, "ensure_bm5", no_bm5)
    monkeypatch.setattr(benchmark_mod, "ensure_dfvf",
                        lambda config: {"plants": plants})

    batch_id = benchmark_mod.build_manifest(
        cfg, n_bm5=0, n_effector_pairs=None, per_org_cap=None)
    manifest = json.loads(
        (cfg.cache_dir / "records" / "batches" / f"{batch_id}.json").read_text()
    )
    assert manifest["n_bm5"] == 0
    assert manifest["n_effector_pairs"] == 4  # C(3,2) + C(2,2)
    assert all(r.startswith("eff_") for r in manifest["record_ids"])
    rec = ProteinRecord.from_json(
        (cfg.cache_dir / "records" / manifest["record_ids"][0]
         / "record.json").read_text()
    )
    assert rec.flags["benchmark"]["track"] == "effector"


def test_cli_benchmark_gather(isolated_dirs, monkeypatch, tmp_path):
    haddock_ready = tmp_path / "datasets" / "BM5-clean" / "HADDOCK-ready"
    _make_bm5(haddock_ready, {"P001": 1.0, "P002": 2.0})
    dfvf_dir = tmp_path / "datasets" / "DFVF"
    dfvf_dir.mkdir(parents=True)
    plants = dfvf_dir / "plants.txt"
    _make_dfvf(plants, [("Q11111", "Botrytis cinerea", 100),
                        ("Q22222", "Botrytis cinerea", 110)])
    monkeypatch.setattr(benchmark_mod, "ensure_bm5", lambda config: haddock_ready)
    monkeypatch.setattr(benchmark_mod, "ensure_dfvf",
                        lambda config: {"plants": plants})

    res = runner.invoke(app, ["benchmark-gather",
                              "--n-bm5", "2", "--n-effector-pairs", "1"])
    assert res.exit_code == 0, res.output
    assert "benchmark batch" in res.output
    assert "pifbif run pipeline_benchmark" in res.output


# ---------------------------------------------------------------------------
# 4. pipeline loading / validation
# ---------------------------------------------------------------------------

def test_load_pipeline_benchmark(isolated_dirs):
    spec = pipelines_mod.load_pipeline("pipeline_benchmark", Config.load())
    assert spec.get("batch") is True
    assert [s["plugin"] for s in spec["steps"]] == ["benchmark_chain"]


def test_validate_batch_pipeline_accepts_benchmark_chain(isolated_dirs):
    cfg = Config.load()
    reg = default_registry(cfg)
    spec = {"steps": [{"plugin": "benchmark_chain"}]}
    # must not raise (in-process plugin, no record refs)
    pipelines_mod.validate_batch_pipeline("pipeline_benchmark", spec, reg, {})


# ---------------------------------------------------------------------------
# 5. benchmark_chain orchestrator (faked subprocesses)
# ---------------------------------------------------------------------------

def _bm5_files(tmp_path: Path) -> dict:
    d = tmp_path / "bm5" / "P001"
    (d / "ana_scripts").mkdir(parents=True, exist_ok=True)
    rec_pdb = d / "P001_r_u.pdb"
    lig_pdb = d / "P001_l_u.pdb"
    ref_pdb = d / "P001_target.pdb"
    ambig = d / "P001_ambig.tbl"
    contacts5 = d / "ana_scripts" / "target.contacts5"
    for p in (rec_pdb, lig_pdb, ref_pdb):
        p.write_text("ATOM      1  N   ALA A   1\nEND\n")
    ambig.write_text("assign ( resid 1 and segid A)\n")
    contacts5.write_text("69 A CB 76 B NE 4.79\n70 A CB 77 B CB 4.50\n")
    return {"pdb": "P001", "i_rmsd": 1.0,
            "receptor": str(rec_pdb), "ligand": str(lig_pdb),
            "reference": str(ref_pdb), "ambig": str(ambig),
            "contacts5": str(contacts5)}


def test_benchmark_chain_bm5_faked(isolated_dirs, monkeypatch, tmp_path):
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    assert result.data["n_ok"] == 1

    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    assert manifest["n_bm5"] == 1
    e = manifest["entries"][0]
    assert e["status"] == "ok"
    # all three docking conditions scored by caprieval
    assert set(e["docking"]) == {"blind", "restrained", "oracle"}
    for cond in ("blind", "restrained", "oracle"):
        s = e["docking"][cond]
        assert s["best_dockq"] == 0.6
        assert s["best_irmsd"] == 5.0
        assert s["best_lrmsd"] == 8.0
        assert s["best_fnat"] == 0.8
        assert s["top10_success"] is True
    # BOLTZ2 monomer prediction scored vs ground truth (fake PDBs carry no
    # CA atoms -> n_residues 0, metrics None, no error)
    mp = e["monomer_prediction"]
    assert set(mp) == {"receptor", "ligand"}
    for side in ("receptor", "ligand"):
        assert mp[side]["n_residues"] == 0
        assert mp[side]["ca_rmsd"] is None
        assert mp[side]["tm_score"] is None
        assert "error" not in mp[side]
    # contact F1 vs the experimental interface (2 native pairs)
    cs = e["contact_score"]
    assert cs["n_native"] == 2
    assert cs["n_predicted"] == 3
    assert cs["top_L"] == {"tp": 1, "precision": 0.5, "recall": 0.5, "f1": 0.5}
    # per-stage logs exist (work_root convention: batch_<batch_id>)
    logs = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
            / "logs" / "bm5_P001")
    assert (logs / "contact.log").exists()
    assert (logs / "haddock3_blind.log").exists()
    assert (logs / "haddock3_restrained.log").exists()
    assert (logs / "haddock3_oracle.log").exists()
    assert (export_root / "summary.md").exists()


def test_benchmark_bm5_best_of_n_seeds(isolated_dirs, monkeypatch, tmp_path):
    """4.1: ``seeds`` runs each condition once per seed (separate workdirs)
    and reports the best caprieval score across seeds."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench",
                                  "seeds": "1,2",
                                  "bm5_conditions": "blind"})

    def seed_run_step(plugin, record, config, workdir, inputs=None,
                      settings=None, user_settings=None, upstream=None,
                      overrides=None, context="", extra_env=None,
                      config_path=None):
        io = _fake_run_step(plugin, record, config, workdir, inputs,
                            settings, user_settings, upstream, overrides,
                            context, extra_env, config_path)
        # seed 2 (dir name carries _s2) finds a better docked structure
        if getattr(plugin, "name", "") == "haddock3" and "_s2" in str(workdir):
            tsv = (Path(workdir) / "output" / "haddock3_run"
                   / "caprieval" / "capri_ss.tsv")
            tsv.write_text(
                "model\tmd5\tcaprieval_rank\tscore\tirmsd\tfnat\tlrmsd"
                "\tirlrmsd\tdockq\trmsd\tcluster_id\tcluster_ranking"
                "\tmodel-cluster_ranking\n"
                "1\tabc\t1\t100.0\t5.0\t0.8\t8.0\t6.0\t0.9\t10.0\t1\t1\t1\n"
            )
        return io

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", seed_run_step)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    e = manifest["entries"][0]
    assert e["status"] == "ok"
    assert e["haddock3_seeds"] == [1, 2]
    s = e["docking"]["blind"]
    # merged rows: seed 1 dockq 0.6 (fake default) + seed 2 dockq 0.9
    assert s["best_dockq"] == 0.9
    assert s["top10_success"] is True
    # one workdir per seed (multi-seed dir names carry _s<seed>)
    h3 = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark" / "haddock3")
    assert (h3 / "bm5_P001_blind_s1").exists()
    assert (h3 / "bm5_P001_blind_s2").exists()


def test_benchmark_chain_msa_via_fleet(isolated_dirs, monkeypatch, tmp_path):
    """use_fleet=true routes the MSA precompute pass through the fleet."""
    import pifbif.fleet as fleet_mod
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench", "use_fleet": "true"})

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    # Don't depend on the real .pifbif.yaml: a single local worker.
    monkeypatch.setattr(
        fleet_mod.FleetConfig, "from_user_settings",
        classmethod(lambda cls, s: fleet_mod.FleetConfig(workers=[
            fleet_mod.Worker(name="local", ssh=None, cores=8, max_jobs=4)])))
    calls = {}
    def fake_run_msa_items(sequences, fcfg, run_dir, config, cache_root,
                           db_prefix, hhblits, n_cpu=8, timeout=3600.0,
                           exec_fn=None):
        calls["n_unique"] = len(set(sequences.values()))
        return {label: "new" for label in sequences}
    monkeypatch.setattr(fleet_mod, "run_msa_items", fake_run_msa_items)

    # Stage items run in-process through execute_item so the monkeypatched
    # adapter.run_step applies (the real CLI would spawn a subprocess where
    # the fakes do not exist).
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        item = fleet_mod.Item.from_dict(json.loads(payload_path.read_text()))
        io = fleet_mod.execute_item(item, cfg)
        workdir = Path(item.payload.get("workdir", ""))
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps(io))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
    monkeypatch.setattr(fleet_mod, "_exec_on_worker", fake_exec)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    # the fleet MSA path was taken (not the local precompute)
    assert "n_unique" in calls


# ---------------------------------------------------------------------------
# fleet path (3.7): prepare -> dispatch -> finalize
# ---------------------------------------------------------------------------

def _setup_fleet_run(isolated_dirs, monkeypatch, tmp_path, records,
                     settings_extra=None):
    """Set up a benchmark run with use_fleet=true and a faked in-process exec.

    The fake worker has GPUs so the BOLTZ2 (gpus=1) items can be scheduled.
    Returns ``(cfg, ctx, exec_calls)`` where ``exec_calls`` records the item
    ids as they are executed.
    """
    import pifbif.fleet as fleet_mod
    cfg = Config.load()
    ctx = PluginContext(cfg, HttpClient(cfg), record=records[0], records=records,
                        settings={"batch_id": "batch_bench", "use_fleet": "true",
                                  **(settings_extra or {})})
    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    monkeypatch.setattr(
        fleet_mod.FleetConfig, "from_user_settings",
        classmethod(lambda cls, s: fleet_mod.FleetConfig(workers=[
            fleet_mod.Worker(name="local", ssh=None, cores=8, gpus=2,
                             max_jobs=4)])))
    def fake_run_msa_items(sequences, fcfg, run_dir, config, cache_root,
                           db_prefix, hhblits, n_cpu=8, timeout=3600.0,
                           exec_fn=None):
        return {label: "new" for label in sequences}
    monkeypatch.setattr(fleet_mod, "run_msa_items", fake_run_msa_items)
    exec_calls: list[str] = []
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        item = fleet_mod.Item.from_dict(json.loads(payload_path.read_text()))
        io = fleet_mod.execute_item(item, cfg)
        exec_calls.append(item.item_id)
        workdir = Path(item.payload.get("workdir", ""))
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps(io))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
    monkeypatch.setattr(fleet_mod, "_exec_on_worker", fake_exec)
    return cfg, ctx, exec_calls


def _fleet_dir(cfg) -> Path:
    return cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark" / "fleet"


def test_benchmark_fleet_bm5_items_and_deps(isolated_dirs, monkeypatch, tmp_path):
    """The BM5 entry dispatches boltz/contact/haddock3 items with the right
    dependency graph."""
    rec = _make_bm5_record(isolated_dirs, "bm5_P001", _bm5_files(tmp_path))
    cfg, ctx, exec_calls = _setup_fleet_run(isolated_dirs, monkeypatch, tmp_path,
                                             [rec])
    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    payloads = _fleet_dir(cfg) / "payloads"
    ids = {p.stem for p in payloads.glob("*.json")}
    for iid in ("bm5_bm5_P001_boltz_r", "bm5_bm5_P001_boltz_l",
               "bm5_bm5_P001_contact", "bm5_bm5_P001_haddock3_blind",
               "bm5_bm5_P001_haddock3_restrained",
               "bm5_bm5_P001_haddock3_oracle"):
        assert iid in ids, f"missing item {iid}"
    # restrained depends on contact; blind/oracle are independent
    dep = json.loads((payloads / "bm5_bm5_P001_haddock3_restrained.json")
                     .read_text())["depends_on"]
    assert dep == ["bm5_bm5_P001_contact"]
    assert json.loads((payloads / "bm5_bm5_P001_haddock3_blind.json")
                      .read_text())["depends_on"] == []
    # all six stage items ran
    assert len(exec_calls) == 6
    # monomer prediction succeeded (boltz items were scheduled on the GPU worker)
    e = json.loads((cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
                   .read_text())["entries"][0]
    for side in ("receptor", "ligand"):
        assert "error" not in e["monomer_prediction"][side]


def test_benchmark_fleet_bm5_best_of_n_seeds(isolated_dirs, monkeypatch,
                                             tmp_path):
    """4.1: with ``seeds``, each docking condition dispatches one item per
    seed and finalize merges the caprieval rows (best across seeds)."""
    rec = _make_bm5_record(isolated_dirs, "bm5_P001", _bm5_files(tmp_path))
    cfg, ctx, exec_calls = _setup_fleet_run(
        isolated_dirs, monkeypatch, tmp_path, [rec],
        settings_extra={"seeds": "1,2", "bm5_conditions": "blind"})
    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    payloads = _fleet_dir(cfg) / "payloads"
    ids = {p.stem for p in payloads.glob("*.json")}
    assert "bm5_bm5_P001_haddock3_blind_s1" in ids
    assert "bm5_bm5_P001_haddock3_blind_s2" in ids
    # boltz x2 + contact + haddock3 x2 (one per seed)
    assert len(exec_calls) == 5
    e = json.loads(
        (cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
        .read_text())["entries"][0]
    assert e["haddock3_seeds"] == [1, 2]
    assert e["docking"]["blind"]["best_dockq"] == 0.6  # fake's value, merged
    h3 = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark" / "haddock3")
    assert (h3 / "bm5_P001_blind_s1").exists()
    assert (h3 / "bm5_P001_blind_s2").exists()


def test_benchmark_fleet_bm5_resume(isolated_dirs, monkeypatch, tmp_path):
    """A second fleet run reuses all artifacts and executes nothing new."""
    rec = _make_bm5_record(isolated_dirs, "bm5_P001", _bm5_files(tmp_path))
    cfg, ctx, exec_calls = _setup_fleet_run(isolated_dirs, monkeypatch, tmp_path,
                                             [rec])
    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    first_run = list(exec_calls)
    assert len(first_run) == 6
    ctx2 = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                         settings={"batch_id": "batch_bench", "use_fleet": "true"})
    result2 = BenchmarkChainPlugin().run(rec, ctx2)
    assert result2.status == "ok", result2.error
    assert exec_calls == first_run  # nothing new executed


def test_benchmark_fleet_bm5_requeue_stale_done(isolated_dirs, monkeypatch, tmp_path):
    """A 'done' item whose artifacts are missing is requeued and re-run."""
    import pifbif.fleet as fleet_mod
    rec = _make_bm5_record(isolated_dirs, "bm5_P001", _bm5_files(tmp_path))
    cfg, ctx, exec_calls = _setup_fleet_run(isolated_dirs, monkeypatch, tmp_path,
                                             [rec])
    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    n_first = len(exec_calls)
    contact_id = "bm5_bm5_P001_contact"
    st = fleet_mod.ItemState(_fleet_dir(cfg))
    st.mark_done(contact_id, {"status": "ok"})
    contact_dir = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
                   / "entries" / "bm5_P001" / "contact")
    (contact_dir / "done.json").unlink()
    (contact_dir / f"{contact_dir.name}.pred_contact.txt").unlink()
    ctx2 = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                         settings={"batch_id": "batch_bench", "use_fleet": "true"})
    result2 = BenchmarkChainPlugin().run(rec, ctx2)
    assert result2.status == "ok", result2.error
    assert exec_calls[n_first:] == [contact_id]


def test_benchmark_fleet_effector(isolated_dirs, monkeypatch, tmp_path):
    """The effector track dispatches boltz/contact/haddock3 items; contact
    resolves the monomer PDBs on the worker via input_globs."""
    rec = _make_effector_record(isolated_dirs, "eff_0")
    cfg, ctx, exec_calls = _setup_fleet_run(isolated_dirs, monkeypatch, tmp_path,
                                             [rec])
    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    payloads = _fleet_dir(cfg) / "payloads"
    ids = {p.stem for p in payloads.glob("*.json")}
    for iid in ("eff_eff_0_boltz_a", "eff_eff_0_boltz_b", "eff_eff_0_contact",
               "eff_eff_0_haddock3_restrained"):
        assert iid in ids, f"missing item {iid}"
    contact = json.loads((payloads / "eff_eff_0_contact.json").read_text())
    globs = contact["payload"]["input_globs"]
    assert globs["monA"]["dir"].endswith("boltz_monomer_a")
    assert globs["monB"]["dir"].endswith("boltz_monomer_b")
    assert set(contact["depends_on"]) == {"eff_eff_0_boltz_a", "eff_eff_0_boltz_b"}
    h3 = json.loads((payloads / "eff_eff_0_haddock3_restrained.json").read_text())
    assert h3["depends_on"] == ["eff_eff_0_contact"]
    # the effector result carries the PPI score and docking models
    e = json.loads((cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
                   .read_text())["entries"][0]
    assert e["ppi_score"] == 0.9
    assert isinstance(e["docking"]["restrained"], list)


def test_benchmark_fleet_ppi_gate_skip(isolated_dirs, monkeypatch, tmp_path):
    """With a PPI gate, a sub-threshold effector pair is skipped (no items)."""
    rec = _make_effector_record(isolated_dirs, "eff_0")
    cfg, ctx, exec_calls = _setup_fleet_run(
        isolated_dirs, monkeypatch, tmp_path, [rec],
        settings_extra={"ppi_threshold": "0.95"})
    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    # the PPI score (0.9) is <= 0.95 -> skipped, no stage items dispatched
    assert exec_calls == []
    e = json.loads((cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
                   .read_text())["entries"][0]
    assert e["status"] == "skipped"
    assert e["skip_reason"] == "ppi_below_threshold"


def test_benchmark_fleet_entry_failure_isolated(isolated_dirs, monkeypatch, tmp_path):
    """A failed stage item fails its entry but other entries still complete."""
    import pifbif.fleet as fleet_mod
    rec_bm5 = _make_bm5_record(isolated_dirs, "bm5_P001", _bm5_files(tmp_path))
    rec_eff = _make_effector_record(isolated_dirs, "eff_0")
    cfg, ctx, exec_calls = _setup_fleet_run(isolated_dirs, monkeypatch, tmp_path,
                                             [rec_bm5, rec_eff])
    # Make the effector's boltz_a item fail.
    real_exec = fleet_mod._exec_on_worker
    def failing_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        item = fleet_mod.Item.from_dict(json.loads(payload_path.read_text()))
        if item.item_id == "eff_eff_0_boltz_a":
            workdir = Path(item.payload.get("workdir", ""))
            workdir.mkdir(parents=True, exist_ok=True)
            (workdir / "io.json").write_text(json.dumps(
                {"status": "error", "error": "boltz boom", "outputs": {}}))
            return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
        return real_exec(worker, argv, env=env, timeout=timeout)
    monkeypatch.setattr(fleet_mod, "_exec_on_worker", failing_exec)
    result = BenchmarkChainPlugin().run(rec_bm5, ctx)
    assert result.status == "ok", result.error
    entries = {e["entry"]: e for e in json.loads(
        (cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
        .read_text())["entries"]}
    assert entries["bm5_P001"]["status"] == "ok"
    assert entries["eff_0"]["status"] == "error"
    assert "boltz boom" in entries["eff_0"]["error"]


def test_benchmark_chain_msa_serial_by_default(isolated_dirs, monkeypatch, tmp_path):
    """Without use_fleet, the MSA precompute stays local (serial)."""
    import pifbif.fleet as fleet_mod
    import pifbif.msa_precompute as msa_precompute_mod
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    # the conftest stubs precompute to "all cached"; assert it is the path used
    called = {}
    def fake_precompute(cache_root, sequences, db_prefix, hhblits,
                        n_cpu=8, parallel=4, timeout=3600.0, max_cores=16):
        called["n"] = len(sequences)
        return {label: "cached" for label in sequences}
    monkeypatch.setattr(msa_precompute_mod, "precompute", fake_precompute)
    def fake_run_msa_items(*a, **k):
        raise AssertionError("fleet MSA path should not be used without use_fleet")
    monkeypatch.setattr(fleet_mod, "run_msa_items", fake_run_msa_items)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    assert "n" in called  # local precompute was used


def test_benchmark_chain_export_throttled(isolated_dirs, monkeypatch, tmp_path):
    """manifest.jsonl gets one line per entry; the full manifest/summary
    rebuild happens only at the throttle boundary and at the end."""
    cfg = Config.load()
    root = isolated_dirs
    recs = [_make_bm5_record(root, f"bm5_P00{i}", _bm5_files(tmp_path))
            for i in (1, 2, 3)]
    ctx = PluginContext(cfg, HttpClient(cfg), record=recs[0], records=recs,
                        settings={"batch_id": "batch_bench", "export_every": 2})

    writes: list[int] = []
    orig = BenchmarkChainPlugin._write_exports

    def counting_exports(self, ctx, export_root, manifest):
        writes.append(len(manifest["entries"]))
        orig(self, ctx, export_root, manifest)

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    monkeypatch.setattr(BenchmarkChainPlugin, "_write_exports", counting_exports)

    result = BenchmarkChainPlugin().run(recs[0], ctx)
    assert result.status == "ok", result.error
    assert result.data["n_ok"] == 3

    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    # every entry appended to the incremental log immediately
    lines = (export_root / "manifest.jsonl").read_text().strip().splitlines()
    assert [json.loads(line)["entry"] for line in lines] == \
        ["bm5_P001", "bm5_P002", "bm5_P003"]
    # full rebuilds: at the export_every=2 boundary and at the end only
    assert writes == [2, 3]
    manifest = json.loads((export_root / "manifest.json").read_text())
    assert len(manifest["entries"]) == 3
    assert (export_root / "summary.md").exists()


def test_benchmark_chain_resume_seeds_manifest(isolated_dirs, monkeypatch,
                                               tmp_path):
    """A resumed run seeds its manifest from the previous run's export, so
    previously recorded entries are never lost."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})

    # previous run's export: one recorded entry for a record not in this run
    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    export_root.mkdir(parents=True)
    prev = {"batch_id": "batch_bench", "pipeline": "pipeline_benchmark",
            "created_at": "2026-10-17T00:00:00+00:00",
            "n_bm5": 1, "n_effector_pairs": 0, "settings": {},
            "entries": [{"entry": "bm5_P999", "track": "bm5",
                         "status": "ok", "stages": {}, "docking": {}}]}
    (export_root / "manifest.json").write_text(json.dumps(prev))

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error

    manifest = json.loads((export_root / "manifest.json").read_text())
    # seeded entry kept, new entry appended
    assert [e["entry"] for e in manifest["entries"]] == \
        ["bm5_P999", "bm5_P001"]
    # the incremental log is per-run: only this run's entries
    lines = (export_root / "manifest.jsonl").read_text().strip().splitlines()
    assert [json.loads(line)["entry"] for line in lines] == ["bm5_P001"]


# ---------------------------------------------------------------------------
# 1.5: BOLTZ2 with cached HHblits MSAs
# ---------------------------------------------------------------------------

def _seed_msa(cfg, cache_dir, seq: str, tmp_path: Path, name: str) -> None:
    """Store a fake cached MSA for ``seq`` under the default DB prefix."""
    key = msa_cache_mod.msa_key(seq, msa_cache_mod.DEFAULT_UNIREF30_PREFIX)
    a3m = tmp_path / f"{name}.a3m"
    a3m.write_text(f">{name}\nACDE\n")
    msa_cache_mod.store_msa(cache_dir, key, a3m)


def test_benchmark_chain_boltz_uses_cached_msa(isolated_dirs, monkeypatch,
                                               tmp_path):
    """With a cached MSA for the sequence, BOLTZ2's YAML points at it (1.5)
    and the run records msa_source=cache."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})
    settings = {**BenchmarkChainPlugin.DEFAULTS, **ctx.settings}

    pdb = Path(rec.flags["benchmark"]["receptor"])
    seq = benchmark_mod.extract_seq_from_pdb(pdb)
    _seed_msa(cfg, cfg.cache_dir, seq, tmp_path, "seed_r")

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    plugin = BenchmarkChainPlugin()
    mon_dir = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
               / "entries" / "bm5_P001" / "boltz_monomer_r")
    model, source, recomputed = plugin._boltz(ctx, seq, mon_dir, settings,
                                              "t_cached")
    assert source == "cache"
    assert recomputed is False
    yaml = (mon_dir / "protein.yaml").read_text()
    assert "msa: \"" in yaml  # msa points at the cached a3m path
    assert json.loads((mon_dir / "msa_source.json").read_text()) == \
        {"msa": "cache"}


def test_benchmark_chain_boltz_empty_when_no_msa(isolated_dirs, monkeypatch,
                                                 tmp_path):
    """Without a cached MSA, BOLTZ2 runs with msa: empty (as before 1.5)."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})
    settings = {**BenchmarkChainPlugin.DEFAULTS, **ctx.settings}

    pdb = Path(rec.flags["benchmark"]["receptor"])
    seq = benchmark_mod.extract_seq_from_pdb(pdb)

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    plugin = BenchmarkChainPlugin()
    mon_dir = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
               / "entries" / "bm5_P001" / "boltz_monomer_r")
    model, source, recomputed = plugin._boltz(ctx, seq, mon_dir, settings,
                                              "t_empty")
    assert source == "empty"
    assert recomputed is False
    assert "msa: empty" in (mon_dir / "protein.yaml").read_text()
    assert json.loads((mon_dir / "msa_source.json").read_text()) == \
        {"msa": "empty"}


def test_benchmark_chain_boltz_recomputes_when_msa_appears(isolated_dirs,
                                                           monkeypatch,
                                                           tmp_path):
    """A model built with msa: empty is recomputed — and stale downstream
    dirs removed — once a cached MSA becomes available (1.5). A
    cache-backed model is then reused without recomputing."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})
    settings = {**BenchmarkChainPlugin.DEFAULTS, **ctx.settings}

    pdb = Path(rec.flags["benchmark"]["receptor"])
    seq = benchmark_mod.extract_seq_from_pdb(pdb)

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    plugin = BenchmarkChainPlugin()
    entry_dir = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
                 / "entries" / "bm5_P001")
    mon_dir = entry_dir / "boltz_monomer_r"

    # pass 1: no MSA in the cache -> msa: empty
    model, source, recomputed = plugin._boltz(ctx, seq, mon_dir, settings,
                                              "t1")
    assert (source, recomputed) == ("empty", False)

    # an MSA for this sequence now appears in the cache
    _seed_msa(cfg, cfg.cache_dir, seq, tmp_path, "seed_late")

    stale = entry_dir / "contact"
    stale.mkdir(parents=True)
    (stale / "marker.txt").write_text("stale")

    # pass 2: cached MSA available -> recompute + downstream invalidation
    model2, source2, recomputed2 = plugin._boltz(
        ctx, seq, mon_dir, settings, "t2", invalidate=(stale,))
    assert (source2, recomputed2) == ("cache", True)
    assert not stale.exists()  # downstream dir removed
    assert "msa: \"" in (mon_dir / "protein.yaml").read_text()

    # pass 3: model is now cache-backed -> reused, no recompute
    model3, source3, recomputed3 = plugin._boltz(ctx, seq, mon_dir, settings,
                                                 "t3")
    assert (source3, recomputed3) == ("cache", False)
    assert model3 == model2


def test_benchmark_chain_bm5_rescored_when_msa_appears(isolated_dirs,
                                                       monkeypatch, tmp_path):
    """A monomer score computed with msa: empty is re-scored once a cached
    MSA becomes available (1.5)."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench",
                                  "msa_precompute": "false"})

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    plugin = BenchmarkChainPlugin()

    pdb = Path(rec.flags["benchmark"]["receptor"])
    seq = benchmark_mod.extract_seq_from_pdb(pdb)
    score_file = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
                  / "entries" / "bm5_P001" / "boltz_monomer_r" / "score.json")

    # run 1: empty cache -> score recorded with msa: empty
    result = plugin.run(rec, ctx)
    assert result.status == "ok", result.error
    assert json.loads(score_file.read_text())["msa"] == "empty"

    # an MSA for this sequence now appears in the cache
    _seed_msa(cfg, cfg.cache_dir, seq, tmp_path, "seed_late")

    # run 2: the stale score is re-scored with the cached MSA
    result = plugin.run(rec, ctx)
    assert result.status == "ok", result.error
    assert json.loads(score_file.read_text())["msa"] == "cache"


def test_benchmark_chain_effector_records_msa_source(isolated_dirs,
                                                     monkeypatch, tmp_path):
    """The effector track records the MSA source of each monomer in the
    manifest (1.5)."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench",
                                  "msa_precompute": "false"})

    # seed the MSA cache for both monomer sequences
    bm = rec.flags["benchmark"]
    for side in ("a", "b"):
        _seed_msa(cfg, cfg.cache_dir, bm[side]["sequence"], tmp_path,
                  f"seed_{side}")

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    monkeypatch.setattr(
        BenchmarkChainPlugin, "_ppi_scan_effectors",
        lambda self, ctx_, entries, work_root, logs_root, settings:
        {"Q11111__Q22222": 0.9})

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    manifest = json.loads(
        (cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
        .read_text())
    e = manifest["entries"][0]
    assert e["msa_source"] == {"a": "cache", "b": "cache"}


def test_benchmark_chain_effector_faked(isolated_dirs, monkeypatch):
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error

    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    assert manifest["n_effector_pairs"] == 1
    e = manifest["entries"][0]
    assert e["status"] == "ok"
    assert e["ppi_score"] == 0.9
    # restrained docking produced the fake's 2 ranked models; no caprieval
    assert len(e["docking"]["restrained"]) == 2
    assert e["docking"]["restrained"][0].endswith(".pdb")
    # per-stage logs exist (work_root convention: batch_<batch_id>)
    logs = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
            / "logs" / "eff_001")
    assert (logs / "boltz_a.log").exists()
    assert (logs / "boltz_b.log").exists()
    assert (logs / "contact.log").exists()
    assert (logs / "haddock3_restrained.log").exists()
    # PPI scan log at the batch level
    assert (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
            / "logs" / "ppi_scan.log").exists()


def test_benchmark_effector_best_of_n_seeds(isolated_dirs, monkeypatch):
    """4.1: the effector track runs each condition per seed and merges the
    per-seed top models (union, first 3)."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench",
                                  "seeds": "1,2"})

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    e = manifest["entries"][0]
    assert e["status"] == "ok"
    assert e["haddock3_seeds"] == [1, 2]
    models = e["docking"]["restrained"]
    # 2 models per seed dir -> 4 unique paths, first 3 kept
    assert len(models) == 3
    assert any("_s1" in m for m in models)
    assert any("_s2" in m for m in models)
    h3 = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark" / "haddock3")
    assert (h3 / "eff_001_restrained_s1").exists()
    assert (h3 / "eff_001_restrained_s2").exists()


def test_benchmark_chain_effector_ppi_gate_skips(isolated_dirs, monkeypatch):
    """With ppi_threshold set, pairs at/below it are skipped (no BOLTZ2)."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench",
                                 "ppi_threshold": 0.8})

    def no_boltz(self, *a, **k):
        raise AssertionError("_boltz must not be called for a skipped pair")

    monkeypatch.setattr(
        BenchmarkChainPlugin, "_ppi_scan_effectors",
        lambda self, ctx_, entries, work_root, logs_root, settings:
        {"Q11111__Q22222": 0.5})
    monkeypatch.setattr(BenchmarkChainPlugin, "_boltz", no_boltz)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    assert result.data["n_skipped"] == 1
    assert result.data["n_ok"] == 0

    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    e = manifest["entries"][0]
    assert e["status"] == "skipped"
    assert e["skip_reason"] == "ppi_below_threshold"
    assert e["ppi_score"] == 0.5
    assert e["docking"] == {}
    # the summary marks the pair as skipped
    summary = (export_root / "summary.md").read_text()
    assert "skipped (ppi_below_threshold)" in summary


def test_benchmark_chain_effector_ppi_gate_boundary(isolated_dirs, monkeypatch):
    """With ppi_threshold set, the gate is strict: score == threshold skips."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench",
                                 "ppi_threshold": 0.8})

    monkeypatch.setattr(
        BenchmarkChainPlugin, "_ppi_scan_effectors",
        lambda self, ctx_, entries, work_root, logs_root, settings:
        {"Q11111__Q22222": 0.8})
    BenchmarkChainPlugin().run(rec, ctx)
    manifest = json.loads(
        (cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
        .read_text())
    assert manifest["entries"][0]["status"] == "skipped"


def test_benchmark_chain_effector_no_gate_by_default(isolated_dirs, monkeypatch):
    """Default (ppi_threshold=None): even low-PPI pairs are docked."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})

    monkeypatch.setattr(
        BenchmarkChainPlugin, "_ppi_scan_effectors",
        lambda self, ctx_, entries, work_root, logs_root, settings:
        {"Q11111__Q22222": 0.5})

    def reached_boltz(self, *a, **k):
        raise RuntimeError("reached boltz")

    monkeypatch.setattr(BenchmarkChainPlugin, "_boltz", reached_boltz)

    result = BenchmarkChainPlugin().run(rec, ctx)
    manifest = json.loads(
        (cfg.exports_dir / "batch_bench" / "benchmark" / "manifest.json")
        .read_text())
    e = manifest["entries"][0]
    # the pair was NOT skipped: it proceeded to BOLTZ2 (which we made fail)
    assert e["status"] == "error"
    assert "reached boltz" in (e["error"] or "")
    assert e["ppi_score"] == 0.5
    # all entries failed -> the run reports error, but the manifest (with the
    # PPI score) is still exported
    assert result.status == "error"


def test_benchmark_chain_ppi_scan_reuse_guard(isolated_dirs, monkeypatch):
    """A complete ppi_scores.json is reused; the GPU scan is not re-run."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})
    work_root = cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
    ppi_dir = work_root / "ppi"
    ppi_dir.mkdir(parents=True)
    pairs_bytes = json.dumps(
        [{"a": "Q11111", "b": "Q22222", "seq_a": "MKTAYIAK",
          "seq_b": "MKTAYIAK"}]).encode()
    (ppi_dir / "pairs.json").write_bytes(pairs_bytes)
    (ppi_dir / "pairs.sha256").write_text(
        hashlib.sha256(pairs_bytes).hexdigest())
    (ppi_dir / "ppi_scores.json").write_text(json.dumps(
        [{"a": "Q11111", "b": "Q22222", "score": 0.9}]))

    def no_cmd(self, *a, **k):
        raise AssertionError("_run_cmd must not be called when scores exist")

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", no_cmd)
    scores = BenchmarkChainPlugin()._ppi_scan_effectors(
        ctx, [rec.flags["benchmark"]], work_root, work_root / "logs", {})
    assert scores == {"Q11111__Q22222": 0.9}


def test_benchmark_chain_ppi_scan_reuse_hash_mismatch(isolated_dirs, monkeypatch):
    """Scores from a different pair set (same count) are NOT reused: the
    scan re-runs and pairs.sha256 is refreshed to the current pair set."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})
    work_root = cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
    ppi_dir = work_root / "ppi"
    ppi_dir.mkdir(parents=True)
    # stale scores for a DIFFERENT pair set with the same count — the old
    # count-based guard would have wrongly reused these
    (ppi_dir / "pairs.json").write_text(json.dumps(
        [{"a": "Q99999", "b": "Q88888", "seq_a": "XXXX", "seq_b": "YYYY"}]))
    (ppi_dir / "ppi_scores.json").write_text(json.dumps(
        [{"a": "Q99999", "b": "Q88888", "score": 0.1}]))
    (ppi_dir / "pairs.sha256").write_text("0" * 64)

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    scores = BenchmarkChainPlugin()._ppi_scan_effectors(
        ctx, [rec.flags["benchmark"]], work_root, work_root / "logs", {})
    # the re-run scored the CURRENT pair set (fake scan: all 0.9)
    assert scores == {"Q11111__Q22222": 0.9}
    pairs_bytes = json.dumps(
        [{"a": "Q11111", "b": "Q22222", "seq_a": "MKTAYIAK",
          "seq_b": "MKTAYIAK"}]).encode()
    assert (ppi_dir / "pairs.sha256").read_text() == \
        hashlib.sha256(pairs_bytes).hexdigest()


def test_benchmark_chain_entry_failure_isolated(isolated_dirs, monkeypatch, tmp_path):
    """One failing entry must not sink the whole run."""
    cfg = Config.load()
    root = isolated_dirs
    rec_bm5 = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    rec_eff = _make_effector_record(root, "eff_001")
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec_bm5,
                        records=[rec_bm5, rec_eff],
                        settings={"batch_id": "batch_bench"})

    def flaky_boltz(self, ctx_, seq, out_dir, settings, label, log_path=None,
                    invalidate=()):
        raise RuntimeError("boltz OOM (simulated)")

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", _fake_run_step)
    monkeypatch.setattr(BenchmarkChainPlugin, "_boltz", flaky_boltz)

    result = BenchmarkChainPlugin().run(rec_bm5, ctx)
    assert result.status == "ok", result.error

    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    by_id = {e["entry"]: e for e in manifest["entries"]}
    assert by_id["bm5_P001"]["status"] == "ok"
    assert by_id["eff_001"]["status"] == "error"
    assert "OOM" in by_id["eff_001"]["error"]


def test_benchmark_chain_resumes_completed_docking(isolated_dirs, monkeypatch,
                                                  tmp_path):
    """A BM5 condition whose capri_ss.tsv already exists is not re-docked."""
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})

    # pre-create the blind condition's caprieval output + completion marker
    # (work_root convention: cache/work/batch_<batch_id>/benchmark)
    blind_cond_dir = (cfg.cache_dir / "work" / "batch_batch_bench" / "benchmark"
                      / "haddock3" / "bm5_P001_blind")
    blind_dir = blind_cond_dir / "output" / "haddock3_run" / "caprieval"
    blind_dir.mkdir(parents=True)
    (blind_dir / "capri_ss.tsv").write_text(
        "model\tdockq\n1\t0.6\n"
    )
    reuse.write_done(blind_cond_dir, [blind_dir / "capri_ss.tsv"])

    calls: list[str] = []

    def counting_run_step(plugin, record, config, workdir, inputs=None,
                          settings=None, user_settings=None, upstream=None,
                          overrides=None, context="", extra_env=None,
                          config_path=None):
        # count only the haddock3 dockings (boltz/contact also route through
        # run_step since 2.2 but are not what this test counts)
        if getattr(plugin, "name", "") == "haddock3":
            calls.append(str(workdir))
        return _fake_run_step(plugin, record, config, workdir, inputs,
                              settings, user_settings, upstream, overrides,
                              context, extra_env, config_path)

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", counting_run_step)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error
    # only restrained + oracle were (re)run
    assert len(calls) == 2
    assert not any("blind" in c for c in calls)

    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    e = manifest["entries"][0]
    assert e["docking"]["blind"]["best_dockq"] == 0.6  # read from the pre-made tsv


def test_benchmark_chain_condition_failure_isolated(isolated_dirs, monkeypatch,
                                                   tmp_path):
    """A failed BM5 docking condition must not stop the other conditions.

    Blind docking at low sampling can legitimately find no interface
    (prodigyprotein 0/N -> clustfcc crash). The failure is recorded for
    that condition; restrained/oracle and contact scoring still run.
    """
    cfg = Config.load()
    root = isolated_dirs
    rec = _make_bm5_record(root, "bm5_P001", _bm5_files(tmp_path))
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})

    def flaky_run_step(plugin, record, config, workdir, inputs=None,
                       settings=None, user_settings=None, upstream=None,
                       overrides=None, context="", extra_env=None,
                       config_path=None):
        if "blind" in str(workdir):
            raise RuntimeError("no intermolecular contacts (simulated)")
        return _fake_run_step(plugin, record, config, workdir, inputs,
                              settings, user_settings, upstream, overrides,
                              context, extra_env, config_path)

    monkeypatch.setattr(BenchmarkChainPlugin, "_run_cmd", _fake_run_cmd)
    monkeypatch.setattr(adapter_mod, "run_step", flaky_run_step)

    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "ok", result.error

    export_root = cfg.exports_dir / "batch_bench" / "benchmark"
    manifest = json.loads((export_root / "manifest.json").read_text())
    e = manifest["entries"][0]
    assert e["status"] == "ok"
    # blind failed -> recorded as a condition error, not an entry abort
    assert "error" in e["docking"]["blind"]
    assert "contacts" in e["docking"]["blind"]["error"]
    # restrained + oracle still ran and were scored by caprieval
    for cond in ("restrained", "oracle"):
        assert e["docking"][cond]["best_dockq"] == 0.6
    # contact scoring still ran
    assert e["contact_score"]["n_native"] == 2


def test_benchmark_chain_no_entries_error(isolated_dirs):
    cfg = Config.load()
    root = isolated_dirs
    rec = ProteinRecord(record_id="R1",
                        query=Query(type="accession", value="R1"))
    d = root / "cache" / "records" / "R1"
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())
    ctx = PluginContext(cfg, HttpClient(cfg), record=rec, records=[rec],
                        settings={"batch_id": "batch_bench"})
    result = BenchmarkChainPlugin().run(rec, ctx)
    assert result.status == "error"
    assert "no benchmark entries" in result.error


# ---------------------------------------------------------------------------
# 6. scoring helpers
# ---------------------------------------------------------------------------

def test_score_contacts(tmp_path):
    contact = tmp_path / "contact.pred_contact.txt"
    contact.write_text(
        "Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n"
        "1         69:A      ALA       76:B      ASN       0.9                  \n"
        "2         12:A      GLY       20:B      VAL       0.5                  \n"
        "3         70:A      ALA       77:B      ALA       0.4                  \n"
    )
    contacts5 = tmp_path / "target.contacts5"
    contacts5.write_text("69 A CB 76 B NE 4.79\n70 A CB 77 B CB 4.50\n")
    out = BenchmarkChainPlugin._score_contacts(contact, contacts5)
    assert out["n_native"] == 2
    assert out["n_predicted"] == 3
    # top L=2: 1 true positive -> P=R=F1=0.5
    assert out["top_L"] == {"tp": 1, "precision": 0.5, "recall": 0.5, "f1": 0.5}
    # top L/2=1: the best prediction is native -> P=1, R=0.5, F1=2/3 (rounded)
    assert out["top_L2"]["f1"] == 0.6667
    assert out["top_L5"]["f1"] == 0.6667
    assert out["top_L10"]["f1"] == 0.6667


def test_score_contacts_empty_native(tmp_path):
    contact = tmp_path / "contact.pred_contact.txt"
    contact.write_text("Rank      ResIdx1   ResType1  ResIdx2   ResType2  Contact_Probability    \n")
    contacts5 = tmp_path / "target.contacts5"
    contacts5.write_text("")
    assert BenchmarkChainPlugin._score_contacts(contact, contacts5) is None


def test_summarize_capri():
    rows = [
        {"model": "1", "irmsd": "5.0", "fnat": "0.8", "lrmsd": "8.0",
         "dockq": "0.6"},
        {"model": "2", "irmsd": "15.0", "fnat": "0.3", "lrmsd": "20.0",
         "dockq": "0.1"},
    ]
    s = BenchmarkChainPlugin._summarize_capri(rows)
    assert s["n_models"] == 2
    assert s["best_dockq"] == 0.6
    assert s["best_irmsd"] == 5.0
    assert s["best_lrmsd"] == 8.0
    assert s["best_fnat"] == 0.8
    assert s["top10_success"] is True


def test_summarize_capri_no_success():
    rows = [{"model": "1", "irmsd": "30.0", "fnat": "0.1", "lrmsd": "40.0",
             "dockq": "0.05"}]
    s = BenchmarkChainPlugin._summarize_capri(rows)
    assert s["top10_success"] is False
    assert s["best_dockq"] == 0.05


def test_summarize_capri_empty():
    assert BenchmarkChainPlugin._summarize_capri([]) is None


# ---------------------------------------------------------------------------
# 6b. structure scoring (BOLTZ2 monomer prediction vs ground-truth PDB)
# ---------------------------------------------------------------------------

def _write_ca_pdb(path: Path, coords: list[tuple[float, float, float]]) -> None:
    """Write a minimal PDB with one CA atom per residue at the given coords.

    Column layout: serial [6:10], atom name [12:16], resname [17:20],
    chain [21], resseq [22:26], X [30:38], Y [38:46], Z [46:54].
    """
    lines = []
    for i, (x, y, z) in enumerate(coords, start=1):
        lines.append(
            f"ATOM  {i:4d}    CA ALA A{i:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C"
        )
    path.write_text("\n".join(lines) + "\nEND\n")


def test_extract_seq_from_pdb(tmp_path):
    p = tmp_path / "x.pdb"
    p.write_text(
        "ATOM      1  N   ALA A   1\n"
        "ATOM      2  CA  ALA A   1\n"
        "ATOM      3  N   GLY A   2\n"
        "HETATM    4  CA  MSE A   3\n"
        "HETATM    5  O   HOH A 999\n"
        "END\n"
    )
    # ALA + GLY + MSE(->M); water skipped
    assert benchmark_mod.extract_seq_from_pdb(p) == "AGM"


def test_ca_coordinates(tmp_path):
    p = tmp_path / "x.pdb"
    _write_ca_pdb(p, [(1.0, 2.0, 3.0), (4.0, 5.0, 6.0)])
    assert benchmark_mod.ca_coordinates(p) == [(1.0, 2.0, 3.0), (4.0, 5.0, 6.0)]


def test_score_structure_identical(tmp_path):
    coords = [(float(i), 0.0, 0.0) for i in range(10)]
    a = tmp_path / "a.pdb"
    b = tmp_path / "b.pdb"
    _write_ca_pdb(a, coords)
    # pure translation + rotation must be removed by the Kabsch fit
    _write_ca_pdb(b, [(x + 5.0, y - 2.0, z + 1.0) for x, y, z in coords])
    out = benchmark_mod.score_structure(a, b)
    assert out["n_residues"] == 10
    assert out["ca_rmsd"] < 1e-6
    assert out["tm_score"] > 0.999


def test_score_structure_misaligned(tmp_path):
    ref = [(float(i), 0.0, 0.0) for i in range(10)]
    # V-fold: walk out to 5, then fold back 180 deg -> no rigid fit removes it
    # (expected: ca_rmsd ~= 2.83, tm_score ~= 0.50)
    pred = [(float(i), 0.0, 0.0) for i in range(6)] + \
           [(float(10 - i), 0.0, 0.0) for i in range(6, 10)]
    a = tmp_path / "a.pdb"
    b = tmp_path / "b.pdb"
    _write_ca_pdb(a, pred)
    _write_ca_pdb(b, ref)
    out = benchmark_mod.score_structure(a, b)
    assert out["ca_rmsd"] > 2.0
    assert 0.0 < out["tm_score"] < 0.9


def test_score_structure_too_short(tmp_path):
    a = tmp_path / "a.pdb"
    b = tmp_path / "b.pdb"
    _write_ca_pdb(a, [(0.0, 0.0, 0.0), (1.4, 0.0, 0.0)])
    _write_ca_pdb(b, [(0.0, 0.0, 0.0), (1.4, 0.0, 0.0)])
    out = benchmark_mod.score_structure(a, b)
    assert out == {"n_residues": 2, "ca_rmsd": None, "tm_score": None}


def test_score_structure_length_mismatch(tmp_path):
    # paired by order, truncated to the shorter trace
    a = tmp_path / "a.pdb"
    b = tmp_path / "b.pdb"
    _write_ca_pdb(a, [(float(i), 0.0, 0.0) for i in range(5)])
    _write_ca_pdb(b, [(float(i), 0.0, 0.0) for i in range(8)])
    out = benchmark_mod.score_structure(a, b)
    assert out["n_residues"] == 5
    assert out["ca_rmsd"] < 1e-6


# ---------------------------------------------------------------------------
# 7. haddock3 wrapper: caprieval + oracle TBL (fake haddock3 binary)
# ---------------------------------------------------------------------------

def test_haddock3_wrapper_reference_and_oracle_tbl(tmp_path, monkeypatch):
    _fake_haddock3_binary(tmp_path, monkeypatch)

    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA B   1\nEND\n")
    ref = tmp_path / "ref.pdb"
    ref.write_text("ATOM      1  N   ALA A   1\nEND\n")
    oracle = tmp_path / "oracle.tbl"
    oracle.write_text("assign ( resid 1 and segid A)\n")

    wrapper = _render_wrapper(tmp_path)
    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir),
         "", str(ref), str(oracle)],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    wf = (outdir / "workflow.cfg").read_text()
    # caprieval section with the reference + final chain ids
    assert "[caprieval]" in wf
    assert f'reference_fname = "{ref.resolve()}"' in wf
    assert 'receptor_chain = "A"' in wf
    assert 'ligand_chains = ["B"]' in wf
    # the oracle TBL is used directly (no contact-TBL conversion)
    assert f'ambig_fname = "{oracle.resolve()}"' in wf
    assert not (outdir / "contact_restraints.tbl").exists()
    # caprieval ran (the fake wrote the tsv because [caprieval] was present)
    assert (outdir / "haddock3_run" / "caprieval" / "capri_ss.tsv").exists()


def test_haddock3_wrapper_no_reference_no_caprieval(tmp_path, monkeypatch):
    _fake_haddock3_binary(tmp_path, monkeypatch)

    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA B   1\nEND\n")

    wrapper = _render_wrapper(tmp_path)
    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir), ""],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    wf = (outdir / "workflow.cfg").read_text()
    assert "[caprieval]" not in wf
    assert "ambig_fname" not in wf  # blind docking
    assert not (outdir / "haddock3_run" / "caprieval" / "capri_ss.tsv").exists()


def test_haddock3_wrapper_seed_rendered(tmp_path, monkeypatch):
    """The gdock seed is rendered into the workflow (4.1 reproducibility)."""
    _fake_haddock3_binary(tmp_path, monkeypatch)
    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA B   1\nEND\n")
    wrapper = _render_wrapper(tmp_path, seed=7)
    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir), ""],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr + proc.stdout
    wf = (outdir / "workflow.cfg").read_text()
    assert "seed = 7" in wf


def test_haddock3_wrapper_restraints_tbl_missing_fails(tmp_path, monkeypatch):
    _fake_haddock3_binary(tmp_path, monkeypatch)

    rec = tmp_path / "rec.pdb"
    rec.write_text("ATOM      1  N   ALA A   1\nEND\n")
    lig = tmp_path / "lig.pdb"
    lig.write_text("ATOM      1  N   ALA B   1\nEND\n")

    wrapper = _render_wrapper(tmp_path)
    outdir = tmp_path / "out"
    proc = subprocess.run(
        [sys.executable, str(wrapper), str(rec), str(lig), str(outdir),
         "", "", str(tmp_path / "nope.tbl")],
        capture_output=True, text=True,
    )
    assert proc.returncode == 2
    assert "restraints TBL not found" in proc.stderr


# ---------------------------------------------------------------------------
# Effector validation set (4.2)
# ---------------------------------------------------------------------------

def _atom_line(serial, atom, res, chain, resnum, x, y, z, het=False):
    """Build a fixed-width ATOM/HETATM line the parser can read."""
    line = list(" " * 80)
    line[0:6] = list("HETATM" if het else "ATOM  ")
    line[6:11] = list(f"{serial:>5}")
    line[12:16] = list(f"{atom:<4}")
    line[17:20] = list(f"{res:<3}")
    line[21] = chain
    line[22:26] = list(f"{resnum:>4}")
    line[30:38] = list(f"{x:8.3f}")
    line[38:46] = list(f"{y:8.3f}")
    line[46:54] = list(f"{z:8.3f}")
    return "".join(line) + "\n"


def _make_validation_pdb(path: Path) -> None:
    """Two-chain PDB: host A (ALA 1), effector B (GLY 1), + one water."""
    lines = [
        _atom_line(1, "N", "ALA", "A", 1, 0.0, 0.0, 0.0),
        _atom_line(2, "CA", "ALA", "A", 1, 3.8, 0.0, 0.0),
        _atom_line(3, "CB", "ALA", "A", 1, 5.0, 1.2, 0.0),
        _atom_line(4, "N", "GLY", "B", 1, 3.0, 0.0, 0.0),
        _atom_line(5, "CA", "GLY", "B", 1, 3.0, 3.8, 0.0),
        _atom_line(6, "O", "GLY", "B", 1, 4.5, 4.5, 0.0),
        _atom_line(7, "O", "HOH", "A", 100, 9.0, 9.0, 9.0, het=True),
        "END\n",
    ]
    path.write_text("".join(lines))


def _fake_validation_complex():
    return [{"pdb": "TEST", "host": "HostP", "host_chain": "A",
             "effector": "EffP", "effector_chain": "B",
             "pathogen": "Pathogen", "host_organism": "HostOrg",
             "reference": "Ref et al., 2020"}]


def test_load_validation_set():
    """The curated data file lists the validation complexes.

    The set grew from the original 4 effector-host complexes to 19
    (9 effector + 10 plant-plant) for the larger A/B/C co-folding run.
    """
    complexes = benchmark_mod.load_validation_set()
    assert len(complexes) == 19
    # The original 4 effector-host complexes are still present.
    assert {"6G10", "5ZNG", "7B1I", "8R7A"} <= {c["pdb"] for c in complexes}
    cats = {c["category"] for c in complexes}
    assert cats == {"effector", "plant"}
    for c in complexes:
        assert c["host_chain"] and c["effector_chain"]
        assert c["host"] and c["effector"]
        assert c["host_organism"]
        assert c["reference"]
        if c["category"] == "effector":
            assert c["pathogen"]
        else:
            assert c["pathogen"] is None


def test_validation_extract_chain(tmp_path):
    src = tmp_path / "src.pdb"
    _make_validation_pdb(src)
    out = benchmark_mod._extract_chain(src, "A", tmp_path / "host.pdb", "A")
    text = out.read_text()
    assert "ALA" in text
    assert "HOH" not in text  # water dropped
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            assert line[21] == "A"


def test_validation_extract_chain_renumbers(tmp_path):
    src = tmp_path / "src.pdb"
    _make_validation_pdb(src)
    out = benchmark_mod._extract_chain(src, "B", tmp_path / "eff.pdb", "B")
    text = out.read_text()
    assert "GLY" in text
    assert "ALA" not in text
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            assert line[21] == "B"


def test_validation_extract_chain_raises_on_nonstd(tmp_path):
    src = tmp_path / "src.pdb"
    src.write_text(_atom_line(1, "N", "GDP", "A", 1, 0, 0, 0, het=True)
                   + "END\n")
    with pytest.raises(RuntimeError, match="non-standard residue"):
        benchmark_mod._extract_chain(src, "A", tmp_path / "x.pdb", "A")


def test_validation_interface_contacts(tmp_path):
    src = tmp_path / "src.pdb"
    _make_validation_pdb(src)
    host = benchmark_mod._extract_chain(src, "A", tmp_path / "h.pdb", "A")
    eff = benchmark_mod._extract_chain(src, "B", tmp_path / "e.pdb", "B")
    ha = benchmark_mod._chain_atoms(host, "A")
    ea = benchmark_mod._chain_atoms(eff, "B")
    contacts = benchmark_mod._interface_contacts(ha, ea, 5.0)
    assert len(contacts) > 0
    ra, aa, rb, ab, dist = contacts[0]
    assert ra == 1 and rb == 1
    assert 0 < dist <= 5.0


def test_validation_write_contacts5(tmp_path):
    path = tmp_path / "c5"
    benchmark_mod._write_contacts5([(1, "CA", 1, "N", 0.8)], path)
    assert path.read_text() == "1 A CA 1 B N 0.800000\n"


def test_validation_write_ambig(tmp_path):
    contacts = [
        (1, "CA", 1, "N", 0.8),
        (1, "CB", 2, "CA", 3.0),
        (2, "N", 1, "CA", 2.0),
    ]
    path = tmp_path / "ambig.tbl"
    benchmark_mod._write_ambig(contacts, path)
    lines = path.read_text().splitlines()
    assert lines[0] == ""
    assert lines[1] == "! HADDOCK AIR restraints for 1st partner"
    assert lines[2] == "!"
    assert "assign ( resid 1  and segid A)" in lines
    assert "        ( resid 1  and segid B)" in lines
    assert "        ( resid 2  and segid B)" in lines
    assert "assign ( resid 2  and segid A)" in lines
    assert "       )  2.0 2.0 0.0" in lines
    # no trailing '!' after the last block
    assert lines[-1] == "       )  2.0 2.0 0.0"


def test_build_validation_manifest(isolated_dirs, monkeypatch, tmp_path):
    cfg = Config.load()
    src = tmp_path / "src.pdb"
    _make_validation_pdb(src)
    monkeypatch.setattr(benchmark_mod, "load_validation_set",
                        lambda: _fake_validation_complex())
    monkeypatch.setattr(benchmark_mod, "_fetch_pdb",
                        lambda config, pdb_id, dest_dir: src)

    batch_id = benchmark_mod.build_validation_manifest(cfg)
    assert batch_id.startswith("validation_")

    manifest = json.loads(
        (cfg.cache_dir / "records" / "batches" / f"{batch_id}.json").read_text())
    assert manifest["n_validation"] == 1
    assert manifest["record_ids"] == ["val_TEST"]

    rec = ProteinRecord.from_json(
        (cfg.cache_dir / "records" / "val_TEST" / "record.json").read_text())
    bm = rec.flags["benchmark"]
    assert bm["track"] == "effector_validation"
    assert bm["pdb"] == "TEST"
    assert bm["effector"] == "EffP"
    assert bm["host"] == "HostP"
    assert bm["reference_citation"] == "Ref et al., 2020"
    for key in ("receptor", "ligand", "reference", "ambig", "contacts5"):
        assert Path(bm[key]).exists(), key


def test_cli_benchmark_gather_validation(isolated_dirs, monkeypatch, tmp_path):
    src = tmp_path / "src.pdb"
    _make_validation_pdb(src)
    monkeypatch.setattr(benchmark_mod, "load_validation_set",
                        lambda: _fake_validation_complex())
    monkeypatch.setattr(benchmark_mod, "_fetch_pdb",
                        lambda config, pdb_id, dest_dir: src)

    res = runner.invoke(app, ["benchmark-gather", "--validation"])
    assert res.exit_code == 0, res.output
    assert "validation batch" in res.output
    assert "pifbif run pipeline_benchmark" in res.output
