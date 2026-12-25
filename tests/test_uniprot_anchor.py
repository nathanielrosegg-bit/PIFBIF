"""Offline tests for the UniProt anchor extraction (plugins/uniprot.py).

Shapes verified against rest.uniprot.org 2026-12: the fields-restricted
/uniprotkb/search response carries NO ``reviewed``/``ec``/``go`` keys —
review status is ``entryType``, EC numbers live under
``proteinDescription...ecNumbers``, GO annotations under
``uniProtKBCrossReferences`` (database=="GO" with GoTerm "P/C/F:name"),
comment texts use the ``value`` key, and feature types are title case
("Domain", "Natural variant"). Legacy shapes (``reviewed`` boolean, top-level
``ec``/``go`` lists, ``text`` comment key, uppercase feature types) must keep
working for cached fixtures.
"""

from __future__ import annotations

import pytest

from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query
from pifbif.plugins.base import PluginContext
from pifbif.plugins.uniprot import apply_entry

SEQ = "MKTAYIAKQZ"


@pytest.fixture
def isolated_dirs(tmp_path, monkeypatch):
    """Point cache/ and exports/ at a temp dir (AGENTS.md: no temp files elsewhere)."""
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(tmp_path / "exports"))
    return tmp_path


def _record(acc: str = "P04637") -> ProteinRecord:
    return ProteinRecord(record_id=acc, query=Query(type="accession", value=acc))


def _ctx() -> PluginContext:
    cfg = Config.load()
    return PluginContext(cfg, HttpClient(cfg), record=None)


# Shape of the live /uniprotkb/search response (fields-restricted), verified
# 2026-12: entryType (no "reviewed"), GO in xrefs, comment texts "value",
# title-case feature types.
LIVE_ENTRY = {
    "primaryAccession": "P04637",
    "uniProtkbId": "P53_HUMAN",
    "entryType": "UniProtKB reviewed (Swiss-Prot)",
    "extraAttributes": {"uniParcId": "UPI00000015C9"},
    "genes": [{"geneName": {"value": "TP53"}, "synonyms": [{"value": "p53"}]}],
    "organism": {"taxonId": 9606, "scientificName": "Homo sapiens"},
    "proteinDescription": {
        "recommendedName": {"fullName": {"value": "Cellular tumor antigen p53"}},
    },
    "sequence": {"value": SEQ},
    "uniProtKBCrossReferences": [
        {"database": "GO", "id": "GO:0003700",
         "properties": [{"key": "GoTerm", "value": "F:DNA-binding transcription factor activity"},
                        {"key": "GoEvidenceType", "value": "IDA:UniProtKB"}],
         "evidences": [{"evidenceCode": "ECO:0000314", "source": "PubMed", "id": "28842590"}]},
        {"database": "GO", "id": "GO:0005634",
         "properties": [{"key": "GoTerm", "value": "C:nucleus"}]},
        {"database": "GO", "id": "GO:0006915",
         "properties": [{"key": "GoTerm", "value": "P:apoptotic process"}]},
        {"database": "InterPro", "id": "IPR002118"},
    ],
    "comments": [
        {"commentType": "FUNCTION",
         "texts": [{"value": "Multifunctional transcription factor.",
                    "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed",
                                   "id": "11025664"}]}]},
        {"commentType": "SUBCELLULAR LOCATION", "texts": [{"value": "Nucleus; cytoplasm."}]},
        {"commentType": "PTM",
         "texts": [{"value": "Phosphorylated.",
                    "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed",
                                   "id": "9999999"}]}]},
        # live DISEASE shape: structured "disease" object, NO top-level texts
        {"commentType": "DISEASE",
         "disease": {"diseaseId": "Li-Fraumeni syndrome", "diseaseAccession": "DI-00519",
                     "acronym": "LS",
                     "description": "An autosomal dominant cancer predisposition syndrome."},
         "note": {"texts": [{"value": "The disease may be caused by variants."}]}},
    ],
    "features": [
        {"type": "Domain", "location": {"start": {"value": 100}, "end": {"value": 290}},
         "description": "p53 core domain"},
        {"type": "Natural variant",
         "location": {"start": {"value": 175, "modifier": "EXACT"},
                      "end": {"value": 175, "modifier": "EXACT"}},
         "description": "in a sporadic cancer; R175H", "featureId": "VAR_044543"},
        # topology + structured PTMs (CRK28-style shapes, verified live 2026-12)
        {"type": "Topological domain",
         "location": {"start": {"value": 25}, "end": {"value": 288}},
         "description": "Extracellular"},
        {"type": "Transmembrane",
         "location": {"start": {"value": 289}, "end": {"value": 309}},
         "description": "Helical"},
        {"type": "Topological domain",
         "location": {"start": {"value": 310}, "end": {"value": 683}},
         "description": "Cytoplasmic"},
        {"type": "Modified residue",
         "location": {"start": {"value": 434}, "end": {"value": 434}},
         "description": "Phosphotyrosine",
         "evidences": [{"evidenceCode": "ECO:0000250", "source": "UniProtKB", "id": "O48814"},
                       {"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "12345678"}]},
        {"type": "Glycosylation",
         "location": {"start": {"value": 30}, "end": {"value": 30}},
         "description": "N-linked (GlcNAc...) asparagine"},
    ],
}


def test_apply_entry_live_shape(isolated_dirs):
    rec = _record()
    apply_entry(rec, LIVE_ENTRY, _ctx())
    # identity + tier
    assert rec.accessions.uniprot == "P04637"
    assert rec.accessions.other["uniprot_id"] == "P53_HUMAN"
    assert rec.accessions.other["uniparc"] == "UPI00000015C9"
    assert rec.sequence.source_tier == "uniprot_reviewed"
    assert rec.gene.primary == "TP53" and rec.gene.synonyms == ["p53"]
    assert rec.organism.taxon_id == 9606
    assert rec.protein_name == "Cellular tumor antigen p53"
    # GO from xrefs, categories mapped from the GoTerm prefix
    go = {f.go_id: f for f in rec.function if f.go_id}
    assert set(go) == {"GO:0003700", "GO:0005634", "GO:0006915"}
    assert go["GO:0003700"].category == "MF"
    assert go["GO:0003700"].term == "DNA-binding transcription factor activity"
    assert go["GO:0005634"].category == "CC"
    assert go["GO:0006915"].category == "BP"
    # comment texts (live "value" key)
    free_terms = [f.term for f in rec.function if not f.go_id]
    assert "Multifunctional transcription factor." in free_terms
    assert rec.subcellular_location[0].location == "Nucleus; cytoplasm."
    assert rec.localization.standard == "Nucleus; cytoplasm."
    assert rec.ptms[0].description == "Phosphorylated."
    assert rec.ptms[0].pmids == ["9999999"]  # comment-text evidence citation
    assert rec.disease[0].name == "Li-Fraumeni syndrome"
    assert rec.disease[0].id == "DI-00519"
    assert "predisposition" in (rec.disease[0].description or "")
    # features (title-case types)
    assert len(rec.domains) == 1
    assert rec.domains[0].id == "p53 core domain"
    assert rec.domains[0].start == 100 and rec.domains[0].end == 290
    assert len(rec.variants) == 1
    assert rec.variants[0].position == "175"
    assert rec.variants[0].type == "Natural variant"
    # membrane topology (Transmembrane / Topological domain features)
    assert len(rec.topology) == 3
    tm = next(t for t in rec.topology if t.kind == "transmembrane")
    assert tm.start == 289 and tm.end == 309
    assert tm.description == "Helical" and tm.side is None
    ext = next(t for t in rec.topology if t.side == "extracellular")
    assert ext.kind == "topological_domain"
    assert ext.start == 25 and ext.end == 288
    cyt = next(t for t in rec.topology if t.side == "cytoplasmic")
    assert cyt.kind == "topological_domain"
    assert cyt.start == 310 and cyt.end == 683
    # structured PTMs (Modified residue / Glycosylation) with citations
    by_pos = {p.position: p for p in rec.ptms if p.position}
    assert by_pos["434"].type == "modified residue"
    assert by_pos["434"].description == "Phosphotyrosine"
    assert by_pos["434"].pmids == ["12345678"]  # PubMed only; similarity xref is not a citation
    assert "ECO:0000250:UniProtKB:O48814" in by_pos["434"].evidence
    assert by_pos["30"].type == "glycosylation"
    assert by_pos["30"].description == "N-linked (GlcNAc...) asparagine"


def test_apply_entry_unreviewed_tier(isolated_dirs):
    entry = dict(LIVE_ENTRY, entryType="UniProtKB unreviewed (TrEMBL)")
    rec = _record()
    apply_entry(rec, entry, _ctx())
    assert rec.sequence.source_tier == "uniprot_unreviewed"


def test_apply_entry_ec_from_ecnumbers(isolated_dirs):
    entry = dict(LIVE_ENTRY)
    entry["proteinDescription"] = {
        "recommendedName": {
            "fullName": {"value": "Glutamate dehydrogenase 1, mitochondrial"},
            "ecNumbers": [{"value": "1.4.1.4",
                           "evidences": [{"source": "PubMed", "id": "11032875"}]}],
        },
    }
    rec = _record()
    apply_entry(rec, entry, _ctx())
    assert rec.enzyme.ec == "1.4.1.4"


def test_apply_entry_ec_from_alternative_names(isolated_dirs):
    entry = dict(LIVE_ENTRY)
    entry["proteinDescription"] = {
        "recommendedName": {"fullName": {"value": "Some protein"}},
        "alternativeNames": [{"ecNumbers": [{"value": "2.7.10.1"}]}],
    }
    rec = _record()
    apply_entry(rec, entry, _ctx())
    assert rec.enzyme.ec == "2.7.10.1"


def test_apply_entry_legacy_shape(isolated_dirs):
    """Cached/legacy fixtures: reviewed bool, top-level ec/go, text key,
    uppercase feature types — all must still extract."""
    entry = {
        "primaryAccession": "P00533",
        "reviewed": True,
        "genes": [{"geneName": {"value": "EGFR"}}],
        "organism": {"taxonId": 9606, "scientificName": "Homo sapiens"},
        "proteinDescription": {"recommendedName": {"fullName": {"value": "EGFR"}}},
        "sequence": {"value": SEQ},
        "ec": ["1.10.1.2"],
        "go": [{"id": "GO:0004866", "term": "growth factor receptor binding",
                "category": "MF"}],
        "comments": [{"commentType": "SUBCELLULAR LOCATION",
                      "texts": [{"text": "Cell membrane."}]}],
        "features": [{"type": "DOMAIN",
                      "location": {"start": {"value": 624}, "end": {"value": 768}},
                      "description": "EGF-like"}],
    }
    rec = _record("P00533")
    apply_entry(rec, entry, _ctx())
    assert rec.sequence.source_tier == "uniprot_reviewed"
    assert rec.enzyme.ec == "1.10.1.2"
    assert rec.function[0].go_id == "GO:0004866"
    assert rec.subcellular_location[0].location == "Cell membrane."
    assert rec.domains[0].id == "EGF-like"
    assert rec.domains[0].start == 624 and rec.domains[0].end == 768


def test_disease_legacy_texts_fallback(isolated_dirs):
    """Older fixtures put the disease name in comment texts only."""
    entry = {
        "primaryAccession": "P00533",
        "comments": [{"commentType": "DISEASE", "texts": [{"text": "Legacy disease name."}]}],
    }
    rec = _record("P00533")
    apply_entry(rec, entry, _ctx())
    assert rec.disease[0].name == "Legacy disease name."
    assert rec.disease[0].id is None


def test_go_xref_dedupe_with_legacy_go_list(isolated_dirs):
    """When both shapes are present (same go_id), the legacy entry wins and
    the xref duplicate is skipped — no double annotation."""
    entry = dict(LIVE_ENTRY)
    entry["go"] = [{"id": "GO:0003700", "term": "legacy term", "category": "MF"}]
    rec = _record()
    apply_entry(rec, entry, _ctx())
    hits = [f for f in rec.function if f.go_id == "GO:0003700"]
    assert len(hits) == 1
    assert hits[0].term == "legacy term"


def test_variant_without_position(isolated_dirs):
    entry = dict(LIVE_ENTRY)
    entry["features"] = [{"type": "Natural variant", "description": "no location given"}]
    rec = _record()
    apply_entry(rec, entry, _ctx())
    assert len(rec.variants) == 1
    assert rec.variants[0].position is None
    assert rec.variants[0].type == "Natural variant"
