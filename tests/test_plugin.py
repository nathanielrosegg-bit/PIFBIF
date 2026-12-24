"""Plugin-system smoke tests: user commands and their expected output.

This file doubles as living documentation. For each command a user would
run, the expected output of a *functional* plugin system is shown below and
then asserted by the corresponding test. All tests run offline: the UniProt
anchor is mocked (canned search payload) and all filesystem traffic is
confined to a pytest temp dir via ``PIFBIF_CACHE_DIR`` / ``PIFBIF_EXPORTS_DIR``.

Commands and expected output
=============================

1. ``pifbif version``

   $ pifbif version
   pifbif 0.1.0

2. ``pifbif plugins`` — list discovered plugins (built-ins are in-process;
   user plugins under ``plugins/<name>/plugin.yaml`` appear as external)

   $ pifbif plugins
   name         kind       default  external   description
   analysis     analysis   True     no
   brenda       source     True     no
   interpro     source     True     no
   kegg         source     True     no
   pfam         source     True     no
   string       source     True     no
   uniprot      source     True     no

3. ``pifbif gather`` — resolve a query into complete records (here: the
   UniProt anchor + light analysis, no live network). ``--plugins`` is a
   repeatable flag (typer list option):

   $ pifbif gather P00533 --plugins uniprot --plugins analysis

   === P00533 ===
     protein: Epidermal growth factor receptor  gene: EGFR
     organism: Homo sapiens
     sequence: 8 aa (tier uniprot_reviewed)
     domains: 1  interactions: 0  pathways: 0  references: 0
     completeness: 0.625
      [+] uniprot
      [+] analysis

   1 record(s) written to exports/

   (record cached at cache/records/P00533/record.json; exports written to
   exports/P00533/{P00533.json,P00533.md,P00533.fasta,P00533.csv})

4. ``pifbif show`` — print a cached record summary

   $ pifbif show P00533
   Record: P00533
     protein: Epidermal growth factor receptor  gene: EGFR
     organism: Homo sapiens (taxon 9606)
     sequence: 8 aa, md5 <md5 of MKTAYIAK>, tier uniprot_reviewed
     localization: Cell membrane.  (flag loc=Cell membrane.)
     domains: 1  ptms: 0  variants: 0
     interactions: 0  pathways: 0  references: 0
     ec: 1.10.1.2
     completeness: 0.625
     provenance:
       ok       uniprot
       ok       analysis

   ``pifbif show P00533 --full`` prints the full JSON record.
   ``pifbif show NOPE`` exits 1 with:
   no cached record 'NOPE' (run `pifbif gather` first)

5. ``pifbif export`` — re-export a cached record

   $ pifbif export P00533
   <exports>/P00533/P00533.json
   <exports>/P00533/P00533.md
   <exports>/P00533/P00533.fasta
   <exports>/P00533/P00533.csv

6. ``pifbif run`` — run a pipeline or a single installed plugin:

   $ pifbif run <pipeline-or-plugin> <record-or-batch-id>
   (an unknown name exits 1 with "unknown plugin or chain ...")

7. Local FASTA input (P7):

   $ pifbif gather seq.fasta --plugins analysis

8. ``pifbif`` with no arguments prints the help (Usage + command list).
   === <path>/seq.fasta_unknown ===
     protein: test protein  gene: EGFR
     organism: ?
     sequence: 8 aa (tier file)
     ...
      [-] uniprot (file input; UniProt search not used)
      [+] analysis
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

import pifbif.pipeline as pipeline_mod
from pifbif import __version__
from pifbif.cli import app
from pifbif.config import Config
from pifbif.models import ProteinRecord
from pifbif.plugins import (
    ExternalPlugin,
    PluginRegistry,
    clear_registry_cache,
    default_registry,
)
from pifbif.plugins.base import BasePlugin, PluginKind

runner = CliRunner()

BUILTIN_PLUGIN_NAMES = ("alphafold", "analysis", "benchmark_chain", "brenda", "chembl", "clinvar", "effector_scanner", "epmc", "hpa", "intact", "interpro", "kegg", "mobidb", "oma", "openalex", "pdb", "pdbe", "pfam", "ppi_chain", "quickgo", "reactome", "string", "taxonomy", "uniprot")
# P8 predictors (default) + 14 optional plugins + heavy predictors boltz2 and
# haddock3 + install-flow test plugins esmfold/mmseqs2 (git/download flows):
# external, installable, not installed yet.
EXTERNAL_PLUGIN_NAMES = (
    "apoplastp", "boltz2", "caretta", "chimerax", "deeplloc2", "deeptmhmm",
    "effectorp", "emboss", "esmfold", "fastaorganiser", "frustratometer",
    "fungismash", "getarea", "haddock3", "jackhmmer", "mmseqs2", "pplm",
    "signalp6", "surfmap", "targetp", "taxonkit", "tmbed",
)
ALL_PLUGIN_NAMES = BUILTIN_PLUGIN_NAMES + EXTERNAL_PLUGIN_NAMES

SEQ = "MKTAYIAK"
SEQ_MD5 = hashlib.md5(SEQ.encode()).hexdigest()

# Canned UniProt /uniprotkb/search entry (shape verified against the live API).
CANNED_UNIPROT_ENTRY = {
    "primaryAccession": "P00533",
    "uniProtkbId": "P00533-12345678",
    "reviewed": True,
    "genes": [
        {"geneName": {"value": "EGFR"}, "synonyms": [{"value": "ERBB1"}, {"value": "HER1"}]}
    ],
    "organism": {"taxonId": 9606, "scientificName": "Homo sapiens"},
    "proteinDescription": {
        "recommendedName": {"fullName": {"value": "Epidermal growth factor receptor"}}
    },
    "sequence": {"value": SEQ},
    "ec": ["1.10.1.2"],
    "go": [
        {"id": "GO:0004866", "term": "growth factor receptor binding", "category": "MF"}
    ],
    "comments": [
        {
            "commentType": "SUBCELLULAR LOCATION",
            "texts": [{"text": "Cell membrane."}],
        }
    ],
    "features": [
        {
            "type": "DOMAIN",
            "location": {"start": {"value": 624}, "end": {"value": 768}},
            "description": "EGF-like",
        }
    ],
}


@pytest.fixture
def isolated_dirs(tmp_path, monkeypatch):
    """Point cache/ and exports/ at a temp dir (AGENTS.md: no temp files elsewhere)."""
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(tmp_path / "exports"))
    return tmp_path


def _mock_uniprot_anchor(monkeypatch) -> None:
    """Make the UniProt anchor (and its NCBI side calls) deterministic/offline."""
    monkeypatch.setattr(pipeline_mod, "search_uniprot", lambda ctx, query, size=None: [CANNED_UNIPROT_ENTRY])
    monkeypatch.setattr(pipeline_mod, "fetch_references", lambda entry, ctx: [])
    monkeypatch.setattr(pipeline_mod, "fetch_cds", lambda record, ctx: None)


def _gather_mocked(monkeypatch) -> None:
    _mock_uniprot_anchor(monkeypatch)
    result = runner.invoke(
        app, ["gather", "P00533", "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert result.exit_code == 0, result.output


# ---------------------------------------------------------------------------
# 1. version
# ---------------------------------------------------------------------------

def test_version_command(isolated_dirs):
    result = runner.invoke(app, ["version"])
    assert result.exit_code == 0
    assert result.output.strip() == f"pifbif {__version__}"


# ---------------------------------------------------------------------------
# 2. plugins (discovery + listing)
# ---------------------------------------------------------------------------

def test_plugins_command_lists_all_plugins(isolated_dirs):
    result = runner.invoke(app, ["plugins"])
    assert result.exit_code == 0
    lines = result.output.strip().splitlines()
    assert lines[0].split()[:5] == ["name", "kind", "default", "external", "installed"]
    rows = [line.split() for line in lines[1:] if line.strip()]
    assert [row[0] for row in rows] == sorted(ALL_PLUGIN_NAMES)
    by_name = {row[0]: row for row in rows}
    for name in BUILTIN_PLUGIN_NAMES:
        assert by_name[name][3] == "no"   # in-process, not external
        assert by_name[name][4] == "yes"  # always installed
    for name in EXTERNAL_PLUGIN_NAMES:
        assert by_name[name][3] == "yes"  # external (conda env + command)
        assert by_name[name][4] == "no"   # not installed yet


def test_registry_discovers_builtins_with_valid_manifests(isolated_dirs):
    reg = default_registry(Config.load())
    assert set(BUILTIN_PLUGIN_NAMES) <= set(reg.names())
    for name in BUILTIN_PLUGIN_NAMES:
        plugin = reg.get(name)
        assert isinstance(plugin, BasePlugin)
        manifest = plugin.manifest()  # must not raise (was a FieldInfo bug)
        assert manifest.name == name
        assert manifest.module == f"pifbif.plugins.{name}"
        # ppi_chain, benchmark_chain and effector_scanner are batch
        # orchestrators (not gather plugins) -> default=False; every other
        # builtin runs by default in gather.
        assert manifest.default is (
            name not in ("ppi_chain", "benchmark_chain", "effector_scanner"))
        assert not plugin.is_external


def test_default_registry_is_cached_per_config(isolated_dirs):
    """default_registry builds once per config object (2.4): the heavy
    orchestrators call it on every BOLTZ2 / contact / HADDOCK3 stage."""
    cfg = Config.load()
    reg1 = default_registry(cfg)
    reg2 = default_registry(cfg)
    assert reg1 is reg2  # same config -> same cached registry
    cfg2 = Config.load()
    reg3 = default_registry(cfg2)
    assert reg3 is not reg1  # different config object -> different registry
    clear_registry_cache()
    reg4 = default_registry(cfg)
    assert reg4 is not reg1  # cache cleared -> rebuilt


def test_registry_discovers_external_plugin_from_manifest(tmp_path):
    root = tmp_path / "proj"
    plugin_dir = root / "plugins" / "demo_heavy"
    plugin_dir.mkdir(parents=True)
    (plugin_dir / "plugin.yaml").write_text(
        yaml.safe_dump(
            {
                "name": "demo_heavy",
                "version": "0.1.0",
                "kind": "heavy",
                "description": "Demo external heavy plugin",
                "conda_env": "demo_env",
                "command": "python -m demo_heavy",
                "default": False,
                "requires_gpu": True,
            }
        )
    )
    reg = PluginRegistry()
    reg.discover(Config.load(str(root)))
    plugin = reg.get("demo_heavy")
    assert isinstance(plugin, ExternalPlugin)
    assert plugin.is_external
    assert plugin.conda_env == "demo_env"
    assert plugin.command == "python -m demo_heavy"
    assert plugin.manifest().kind == PluginKind.HEAVY


# ---------------------------------------------------------------------------
# 3. gather (functional plugin run, offline)
# ---------------------------------------------------------------------------

def test_gather_command_output(isolated_dirs, monkeypatch):
    _gather_mocked(monkeypatch)
    result = runner.invoke(
        app, ["gather", "P00533", "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert result.exit_code == 0
    out = result.output
    assert "=== P00533 ===" in out
    assert "protein: Epidermal growth factor receptor  gene: EGFR" in out
    assert "organism: Homo sapiens" in out
    assert f"sequence: {len(SEQ)} aa (tier uniprot_reviewed)" in out
    assert "domains: 1  interactions: 0  pathways: 0  references: 0" in out
    # 10 of 16 completeness sections filled (empty model sections count as
    # present; lists such as ptms/variants/interactions are empty).
    assert "completeness: 0.625" in out
    assert "[+] uniprot" in out
    assert "[+] analysis" in out
    assert "1 record(s) written to exports/" in out


def test_gather_writes_cache_and_exports(isolated_dirs, monkeypatch):
    _gather_mocked(monkeypatch)
    runner.invoke(
        app, ["gather", "P00533", "--plugins", "uniprot", "--plugins", "analysis"]
    )

    rec_path = isolated_dirs / "cache" / "records" / "P00533" / "record.json"
    assert rec_path.exists()
    rec = ProteinRecord.from_json(rec_path.read_text())
    assert rec.record_id == "P00533"
    assert rec.protein_name == "Epidermal growth factor receptor"
    assert rec.gene.primary == "EGFR"
    assert rec.organism.taxon_id == 9606
    assert rec.sequence.seq == SEQ
    assert rec.sequence.md5 == SEQ_MD5
    assert rec.enzyme.ec == "1.10.1.2"
    assert rec.localization.standard == "Cell membrane."
    assert rec.provenance_status("uniprot") == "ok"
    assert rec.provenance_status("analysis") == "ok"

    for fmt in ("json", "md", "fasta", "csv"):
        assert (isolated_dirs / "exports" / "P00533" / f"P00533.{fmt}").exists()

    fasta = (isolated_dirs / "exports" / "P00533" / "P00533.fasta").read_text()
    assert f">protein P00533 Epidermal growth factor receptor len={len(SEQ)}" in fasta
    assert SEQ in fasta


def test_gather_fasta_file_input(isolated_dirs, tmp_path, monkeypatch):
    _mock_uniprot_anchor(monkeypatch)
    fasta = tmp_path / "seq.fasta"
    fasta.write_text(">EGFR test protein\n" + SEQ + "\n")
    result = runner.invoke(app, ["gather", str(fasta), "--plugins", "analysis"])
    assert result.exit_code == 0
    out = result.output
    assert "protein: test protein  gene: EGFR" in out
    assert f"sequence: {len(SEQ)} aa (tier file)" in out
    assert "[-] uniprot (file input; UniProt search not used)" in out
    assert "[+] analysis" in out
    assert "1 record(s) written to exports/" in out


# ---------------------------------------------------------------------------
# 4. show
# ---------------------------------------------------------------------------

def test_show_command_output(isolated_dirs, monkeypatch):
    _gather_mocked(monkeypatch)
    result = runner.invoke(app, ["show", "P00533"])
    assert result.exit_code == 0
    out = result.output
    assert "Record: P00533" in out
    assert "protein: Epidermal growth factor receptor  gene: EGFR" in out
    assert "organism: Homo sapiens (taxon 9606)" in out
    assert f"sequence: {len(SEQ)} aa, md5 {SEQ_MD5}, tier uniprot_reviewed" in out
    assert "localization: Cell membrane.  (flag loc=Cell membrane.)" in out
    assert "domains: 1  ptms: 0  variants: 0" in out
    assert "interactions: 0  pathways: 0  references: 0" in out
    assert "ec: 1.10.1.2" in out
    assert "completeness: 0.625" in out
    prov_lines = [line for line in out.splitlines() if "uniprot" in line and line.strip().startswith("ok")]
    assert prov_lines, "expected an 'ok uniprot' provenance line"


def test_show_full_prints_json(isolated_dirs, monkeypatch):
    _gather_mocked(monkeypatch)
    result = runner.invoke(app, ["show", "P00533", "--full"])
    assert result.exit_code == 0
    payload = json.loads(result.output)
    assert payload["record_id"] == "P00533"
    assert payload["sequence"]["seq"] == SEQ


def test_show_missing_record_fails(isolated_dirs):
    result = runner.invoke(app, ["show", "NOPE"])
    assert result.exit_code == 1
    assert "no cached record 'NOPE' (run `pifbif gather` first)" in result.output


# ---------------------------------------------------------------------------
# 5. export
# ---------------------------------------------------------------------------

def test_export_command_output(isolated_dirs, monkeypatch):
    _gather_mocked(monkeypatch)
    result = runner.invoke(app, ["export", "P00533"])
    assert result.exit_code == 0
    lines = result.output.strip().splitlines()
    assert len(lines) == 4
    for line, fmt in zip(lines, ("json", "md", "fasta", "csv")):
        assert line.endswith(f"P00533.{fmt}")
        assert Path(line).exists()


# ---------------------------------------------------------------------------
# 6. run (unknown plugin / chain)
# ---------------------------------------------------------------------------

def test_run_unknown_plugin_or_chain_fails(isolated_dirs):
    result = runner.invoke(app, ["run", "nope"])
    assert result.exit_code == 1
    assert "unknown plugin or chain" in result.output


# ---------------------------------------------------------------------------
# misc
# ---------------------------------------------------------------------------

def test_no_args_shows_help(isolated_dirs):
    result = runner.invoke(app, [])
    # click/typer exits non-zero on a usage error, but the help must be printed.
    assert "Usage:" in result.output
    for cmd in ("gather", "show", "export", "plugins", "run", "version"):
        assert cmd in result.output
