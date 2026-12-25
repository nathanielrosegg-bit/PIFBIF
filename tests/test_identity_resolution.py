"""Offline tests for identity resolution (resolve.py) + pipeline wiring.

Covers: classify_query for RefSeq protein accessions, the resolution chain
(xref search -> NCBI-sequence -> UniParc checksum bridge, with reviewed
preference and version stripping), and the pipeline's ncbi_protein /
FASTA+UniParc paths (resolved, degraded, and no-hit cases). Everything is
monkeypatched at the module boundary — no network, no conda.
"""

from __future__ import annotations

import hashlib
import json

import pytest
from typer.testing import CliRunner

import pifbif.pipeline as pipeline_mod
import pifbif.resolve as resolve_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.pipeline import classify_query
from pifbif.plugins.base import PluginContext
from pifbif.resolve import (
    ResolveResult,
    resolve_ncbi_protein,
    resolve_sequence,
    strip_version,
    uniprot_acc_from_fasta_header,
)

runner = CliRunner()


@pytest.fixture
def isolated_dirs(tmp_path, monkeypatch):
    """Point cache/ and exports/ at a temp dir (AGENTS.md: no temp files elsewhere)."""
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(tmp_path / "exports"))
    return tmp_path


def _ctx() -> PluginContext:
    cfg = Config.load()
    return PluginContext(cfg, HttpClient(cfg), record=None)


# ---------------------------------------------------------------------------
# resolve.py — chain logic
# ---------------------------------------------------------------------------

def test_strip_version():
    assert strip_version("NP_000509.1") == "NP_000509"
    assert strip_version("P68871") == "P68871"
    assert strip_version("A0A341B6I9.1") == "A0A341B6I9"


def test_uniprot_acc_from_fasta_header():
    assert uniprot_acc_from_fasta_header("sp|P68871|HBB_HUMAN Hemoglobin subunit beta") == "P68871"
    assert uniprot_acc_from_fasta_header("tr|A0A2G2XVS9|A0A2G2XVS9_PLAFA") == "A0A2G2XVS9"
    # no explicit UniProt header convention -> no accession
    assert uniprot_acc_from_fasta_header("TP53 Homo sapiens p53") is None
    # the function expects the ">"-stripped header that read_fasta_first returns
    assert uniprot_acc_from_fasta_header(">sp|P68871|HBB_HUMAN") is None
    assert uniprot_acc_from_fasta_header(None) is None
    assert uniprot_acc_from_fasta_header("") is None


def test_classify_query_ncbi_protein():
    assert classify_query("NP_000509.1") == ("ncbi_protein", "NP_000509.1")
    assert classify_query("np_000509") == ("ncbi_protein", "NP_000509")
    assert classify_query("XP_003819077.1") == ("ncbi_protein", "XP_003819077.1")
    assert classify_query("WP_123456789") == ("ncbi_protein", "WP_123456789")
    # unaffected shapes
    assert classify_query("P68871") == ("accession", "P68871")
    assert classify_query("BRCA1") == ("gene", "BRCA1")
    assert classify_query("562") == ("organism", "562")


def test_resolve_xref_hit_prefers_reviewed(isolated_dirs, monkeypatch):
    calls: list[str] = []

    def fake_search(ctx, query, size=10):
        calls.append(query)
        if query.startswith("xref:"):
            return [
                {"primaryAccession": "D9YZU5", "entryType": "UniProtKB unreviewed (TrEMBL)"},
                {"primaryAccession": "P68871", "entryType": "UniProtKB reviewed (Swiss-Prot)"},
            ]
        return []

    monkeypatch.setattr(resolve_mod, "_uniprot_search", fake_search)
    monkeypatch.setattr(
        resolve_mod, "fetch_ncbi_fasta",
        lambda config, acc: pytest.fail("NCBI fetch must not run on an xref hit"),
    )
    res = resolve_ncbi_protein(_ctx(), "NP_000509.1")
    assert res.uniprot == "P68871"  # reviewed wins over the TrEMBL sibling
    assert res.method == "xref_search"
    assert res.candidates == ["D9YZU5", "P68871"]
    assert calls == ["xref:refseq-NP_000509.1"]


def test_resolve_sequence_bridge(isolated_dirs, monkeypatch):
    seq = "MVHLTPEEKSAVTAL"
    seen_md5: list[str] = []

    def fake_search(ctx, query, size=10):
        if query.startswith("xref:"):
            return []
        # batch review-status query
        assert " OR " in query
        return [
            {"primaryAccession": "D9YZU5", "entryType": "UniProtKB unreviewed (TrEMBL)"},
            {"primaryAccession": "P68871", "entryType": "UniProtKB reviewed (Swiss-Prot)"},
        ]

    def fake_uniparc(ctx, md5):
        seen_md5.append(md5)
        return {
            "uniParcId": "UPI00000015C9",
            "uniProtKBAccessions": ["D9YZU5", "P68871", "P68871.1"],
        }

    monkeypatch.setattr(resolve_mod, "_uniprot_search", fake_search)
    monkeypatch.setattr(resolve_mod, "_uniparc_by_checksum", fake_uniparc)
    monkeypatch.setattr(resolve_mod, "fetch_ncbi_fasta", lambda config, acc: (seq, None))
    res = resolve_ncbi_protein(_ctx(), "XP_003819077.1")
    assert res.uniprot == "P68871"
    assert res.method == "sequence_uniparc"
    assert res.uniparc_id == "UPI00000015C9"
    assert res.candidates == ["D9YZU5", "P68871"]  # version stripped, de-duplicated
    assert res.sequence == seq
    assert seen_md5 == [hashlib.md5(seq.encode()).hexdigest()]


def test_resolve_uniparc_only(isolated_dirs, monkeypatch):
    monkeypatch.setattr(resolve_mod, "_uniprot_search", lambda ctx, query, size=10: [])
    monkeypatch.setattr(
        resolve_mod, "_uniparc_by_checksum",
        lambda ctx, md5: {"uniParcId": "UPI0000999999"},
    )
    monkeypatch.setattr(resolve_mod, "fetch_ncbi_fasta", lambda config, acc: ("MKTV", None))
    res = resolve_ncbi_protein(_ctx(), "WP_123456.1")
    assert res.uniprot is None
    assert res.note == "uniparc_only_no_uniprotkb"
    assert res.uniparc_id == "UPI0000999999"
    assert res.sequence == "MKTV"


def test_resolve_not_in_uniparc(isolated_dirs, monkeypatch):
    monkeypatch.setattr(resolve_mod, "_uniprot_search", lambda ctx, query, size=10: [])
    monkeypatch.setattr(resolve_mod, "_uniparc_by_checksum", lambda ctx, md5: None)
    monkeypatch.setattr(resolve_mod, "fetch_ncbi_fasta", lambda config, acc: ("MKTV", None))
    res = resolve_ncbi_protein(_ctx(), "NP_999999.1")
    assert res.uniprot is None
    assert res.note == "not_in_uniparc"
    assert res.sequence == "MKTV"


def test_resolve_ncbi_fetch_failed(isolated_dirs, monkeypatch):
    monkeypatch.setattr(resolve_mod, "_uniprot_search", lambda ctx, query, size=10: [])
    monkeypatch.setattr(resolve_mod, "fetch_ncbi_fasta", lambda config, acc: (None, None))
    res = resolve_ncbi_protein(_ctx(), "NP_999999.1")
    assert res.note == "ncbi_fetch_failed"
    assert res.sequence is None


def _org_entry(acc: str, reviewed: bool, organism: str) -> dict:
    return {
        "primaryAccession": acc,
        "entryType": (
            "UniProtKB reviewed (Swiss-Prot)" if reviewed
            else "UniProtKB unreviewed (TrEMBL)"
        ),
        "organism": {"scientificName": organism},
    }


def _bridge_mocks(monkeypatch, accessions, entries, organism, seq="MVHLTPEEK"):
    """Wire the sequence-bridge path: xref empty, UniParc hit, batch review query."""
    monkeypatch.setattr(
        resolve_mod, "_uniparc_by_checksum",
        lambda ctx, md5: {"uniParcId": "UPI00000015C9", "uniProtKBAccessions": accessions},
    )
    monkeypatch.setattr(resolve_mod, "fetch_ncbi_fasta", lambda config, acc: (seq, organism))

    def fake_search(ctx, query, size=10):
        if query.startswith("xref:"):
            return []
        return entries

    monkeypatch.setattr(resolve_mod, "_uniprot_search", fake_search)


def test_resolve_organism_preference(isolated_dirs, monkeypatch):
    # same-organism reviewed wins over an earlier-in-list cross-species reviewed
    _bridge_mocks(
        monkeypatch,
        accessions=["P68871", "P68873"],
        entries=[
            _org_entry("P68871", True, "Homo sapiens"),
            _org_entry("P68873", True, "Pan troglodytes"),
        ],
        organism="Pan troglodytes",
    )
    res = resolve_ncbi_protein(_ctx(), "XP_003819077.1")
    assert res.uniprot == "P68873"
    assert res.organism == "Pan troglodytes"


def test_resolve_organism_no_match_keeps_reviewed_preference(isolated_dirs, monkeypatch):
    # bonobo input, no bonobo candidate -> first reviewed in candidate order
    _bridge_mocks(
        monkeypatch,
        accessions=["P68873", "P68871"],
        entries=[
            _org_entry("P68873", True, "Pan troglodytes"),
            _org_entry("P68871", True, "Homo sapiens"),
        ],
        organism="Pan paniscus",
    )
    res = resolve_ncbi_protein(_ctx(), "XP_003819077.1")
    assert res.uniprot == "P68873"


def test_resolve_same_organism_trembl_loses_to_reviewed(isolated_dirs, monkeypatch):
    # tier 2 (any reviewed) beats tier 3 (same-organism TrEMBL): literature-rich
    # curated entry wins over a species-matching unreviewed one
    _bridge_mocks(
        monkeypatch,
        accessions=["D9YZU5", "P68873"],
        entries=[
            _org_entry("D9YZU5", False, "Homo sapiens"),
            _org_entry("P68873", True, "Pan troglodytes"),
        ],
        organism="Homo sapiens",
    )
    res = resolve_ncbi_protein(_ctx(), "XP_003819077.1")
    assert res.uniprot == "P68873"


def test_resolve_sequence_single_candidate(isolated_dirs, monkeypatch):
    # single candidate: no batch review query is needed
    monkeypatch.setattr(
        resolve_mod, "_uniprot_search",
        lambda ctx, query, size=10: pytest.fail("no batch query for one candidate"),
    )
    monkeypatch.setattr(
        resolve_mod, "_uniparc_by_checksum",
        lambda ctx, md5: {"uniParcId": "UPI00000015C9", "uniProtKBAccessions": ["P68871"]},
    )
    res = resolve_sequence(_ctx(), "209d686939d0b8d1ea089368150140e2")
    assert res.uniprot == "P68871"
    assert res.method == "sequence_uniparc"
    assert res.uniparc_id == "UPI00000015C9"


def test_resolve_sequence_not_in_uniparc(isolated_dirs, monkeypatch):
    monkeypatch.setattr(resolve_mod, "_uniparc_by_checksum", lambda ctx, md5: None)
    res = resolve_sequence(_ctx(), "deadbeef")
    assert res.note == "not_in_uniparc"
    assert res.uniprot is None


# ---------------------------------------------------------------------------
# pipeline wiring — ncbi_protein and FASTA+UniParc paths
# ---------------------------------------------------------------------------

ENTRY_P68871 = {
    "primaryAccession": "P68871",
    "uniProtkbId": "HBB_HUMAN",
    "entryType": "UniProtKB reviewed (Swiss-Prot)",
    "genes": [{"geneName": {"value": "HBB"}}],
    "organism": {"taxonId": 9606, "scientificName": "Homo sapiens"},
    "proteinDescription": {
        "recommendedName": {"fullName": {"value": "Hemoglobin subunit beta"}},
    },
    "sequence": {"value": "MVHLTPEEKSAVTAL"},
    "uniProtKBCrossReferences": [
        {"database": "GO", "id": "GO:0005813",
         "properties": [{"key": "GoTerm", "value": "C:centrosome"}]},
    ],
    "comments": [],
    "features": [],
}


def _mock_anchor(monkeypatch, entries=None):
    monkeypatch.setattr(
        pipeline_mod, "search_uniprot",
        lambda ctx, q, size=None: [ENTRY_P68871] if entries is None else entries,
    )
    monkeypatch.setattr(pipeline_mod, "fetch_references", lambda entry, ctx: [])
    monkeypatch.setattr(pipeline_mod, "fetch_cds", lambda record, ctx: None)


def _load_record(isolated_dirs, rid: str) -> dict:
    path = isolated_dirs / "cache" / "records" / rid / "record.json"
    return json.loads(path.read_text())


def _only_record(isolated_dirs) -> dict:
    rec_dir = isolated_dirs / "cache" / "records"
    rids = [d.name for d in rec_dir.iterdir() if (d / "record.json").exists()]
    assert len(rids) == 1, rids
    return json.loads((rec_dir / rids[0] / "record.json").read_text())


def test_gather_ncbi_protein_resolved(isolated_dirs, monkeypatch):
    monkeypatch.setattr(
        pipeline_mod, "resolve_ncbi_protein",
        lambda ctx, acc: ResolveResult(
            uniprot="P68871", candidates=["P68871", "D9YZU5"], method="xref_search",
        ),
    )
    _mock_anchor(monkeypatch)
    res = runner.invoke(
        app, ["gather", "NP_000509.1", "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert res.exit_code == 0, res.output
    rec = _load_record(isolated_dirs, "P68871")
    assert rec["accessions"]["uniprot"] == "P68871"
    assert rec["accessions"]["refseq"] == "NP_000509.1"
    assert rec["accessions"]["other"]["ncbi_query"] == "NP_000509.1"
    assert rec["flags"]["identity_resolution"] == "xref_search"
    assert rec["sequence"]["source_tier"] == "uniprot_reviewed"
    assert rec["gene"]["primary"] == "HBB"
    assert rec["function"][0]["go_id"] == "GO:0005813"
    assert rec["function"][0]["category"] == "CC"
    prov = {p["source"]: p["status"] for p in rec["provenance"]}
    assert prov["uniprot"] == "ok"


def test_gather_ncbi_protein_degraded(isolated_dirs, monkeypatch):
    monkeypatch.setattr(
        pipeline_mod, "resolve_ncbi_protein",
        lambda ctx, acc: ResolveResult(
            sequence="MKTVAYIAK", uniparc_id="UPI0000999999",
            organism="Pan paniscus",
            method="uniparc_checksum", note="uniparc_only_no_uniprotkb",
        ),
    )
    _mock_anchor(monkeypatch)
    res = runner.invoke(
        app, ["gather", "WP_123456.1", "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert res.exit_code == 0, res.output
    rec = _load_record(isolated_dirs, "WP_123456.1")
    assert rec["accessions"]["uniprot"] is None
    assert rec["accessions"]["refseq"] == "WP_123456.1"
    assert rec["accessions"]["other"]["uniparc"] == "UPI0000999999"
    assert rec["organism"]["scientific_name"] == "Pan paniscus"
    assert rec["sequence"]["source_tier"] == "ncbi"
    assert rec["sequence"]["seq"] == "MKTVAYIAK"
    assert rec["flags"]["identity_resolution"] == "uniparc_only"
    prov = {p["source"]: p["status"] for p in rec["provenance"]}
    assert prov["uniprot"] == "error"
    assert prov["uniparc"] == "ok"


def test_gather_file_uniparc_anchor(isolated_dirs, monkeypatch, tmp_path):
    fasta = tmp_path / "prot.fasta"
    fasta.write_text(">TP53 Homo sapiens p53\nMKTVAYIAK\n")
    monkeypatch.setattr(
        pipeline_mod, "resolve_sequence",
        lambda ctx, md5: ResolveResult(
            uniprot="P04637", uniparc_id="UPI00000015C9", method="uniparc_checksum",
        ),
    )
    entry = dict(ENTRY_P68871, primaryAccession="P04637", uniProtkbId="P53_HUMAN")
    monkeypatch.setattr(pipeline_mod, "search_uniprot", lambda ctx, q, size=None: [entry])
    monkeypatch.setattr(pipeline_mod, "fetch_references", lambda entry, ctx: [])
    monkeypatch.setattr(pipeline_mod, "fetch_cds", lambda record, ctx: None)
    res = runner.invoke(
        app, ["gather", str(fasta), "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert res.exit_code == 0, res.output
    rec = _load_record(isolated_dirs, "P04637")
    assert rec["accessions"]["uniprot"] == "P04637"
    assert rec["accessions"]["other"]["uniparc"] == "UPI00000015C9"
    assert rec["flags"]["identity_resolution"] == "uniparc_checksum"
    assert rec["query"]["type"] == "file"  # original query preserved
    prov = {p["source"]: p["status"] for p in rec["provenance"]}
    assert prov["uniprot"] == "ok"
    assert prov["uniparc"] == "ok"


def test_gather_file_header_anchor(isolated_dirs, monkeypatch, tmp_path):
    # a FASTA header declaring a UniProt accession anchors directly;
    # UniParc is not consulted
    fasta = tmp_path / "hbb.fasta"
    fasta.write_text(">sp|P68871|HBB_HUMAN Hemoglobin subunit beta\nMVHLTPEEKSAVTAL\n")
    monkeypatch.setattr(
        pipeline_mod, "search_uniprot", lambda ctx, q, size=None: [ENTRY_P68871]
    )
    monkeypatch.setattr(pipeline_mod, "fetch_references", lambda entry, ctx: [])
    monkeypatch.setattr(pipeline_mod, "fetch_cds", lambda record, ctx: None)
    monkeypatch.setattr(
        pipeline_mod, "resolve_sequence",
        lambda ctx, md5: pytest.fail("UniParc must not run when the header declares an accession"),
    )
    res = runner.invoke(
        app, ["gather", str(fasta), "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert res.exit_code == 0, res.output
    rec = _load_record(isolated_dirs, "P68871")
    assert rec["accessions"]["uniprot"] == "P68871"
    assert rec["flags"]["identity_resolution"] == "fasta_header"
    assert rec["query"]["type"] == "file"  # original query preserved
    prov = {p["source"]: p["status"] for p in rec["provenance"]}
    assert prov["uniprot"] == "ok"
    assert "uniparc" not in prov


def test_gather_file_uniparc_only(isolated_dirs, monkeypatch, tmp_path):
    fasta = tmp_path / "prot.fasta"
    fasta.write_text(">unknown protein\nMKTVAYIAK\n")
    monkeypatch.setattr(
        pipeline_mod, "resolve_sequence",
        lambda ctx, md5: ResolveResult(
            uniparc_id="UPI0000999999", method="uniparc_checksum",
            note="uniparc_only_no_uniprotkb",
        ),
    )
    _mock_anchor(monkeypatch)
    res = runner.invoke(
        app, ["gather", str(fasta), "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert res.exit_code == 0, res.output
    rec = _only_record(isolated_dirs)
    assert rec["accessions"]["uniprot"] is None
    assert rec["accessions"]["other"]["uniparc"] == "UPI0000999999"
    assert rec["sequence"]["source_tier"] == "file"
    assert rec["flags"]["identity_resolution"] == "uniparc_only"
    prov = {p["source"]: p["status"] for p in rec["provenance"]}
    assert prov["uniprot"] == "skipped"
    assert prov["uniparc"] == "ok"


def test_gather_file_no_uniparc_hit(isolated_dirs, monkeypatch, tmp_path):
    fasta = tmp_path / "prot.fasta"
    fasta.write_text(">orphan\nMKTVAYIAK\n")
    monkeypatch.setattr(
        pipeline_mod, "resolve_sequence", lambda ctx, md5: ResolveResult(note="not_in_uniparc")
    )
    _mock_anchor(monkeypatch)
    res = runner.invoke(
        app, ["gather", str(fasta), "--plugins", "uniprot", "--plugins", "analysis"]
    )
    assert res.exit_code == 0, res.output
    rec = _only_record(isolated_dirs)
    prov = {p["source"]: p["status"] for p in rec["provenance"]}
    assert prov.get("uniprot") == "skipped"
    assert "uniparc" not in prov  # no UniParc hit -> no UniParc provenance
    assert rec["flags"]["identity_resolution"] == "none"
