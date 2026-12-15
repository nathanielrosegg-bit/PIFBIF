"""Offline tests for the ProteinRecord data model."""

from pifbif.models import (
    ProteinRecord,
    ProvenanceEntry,
    Query,
)


def make_record() -> ProteinRecord:
    return ProteinRecord(record_id="P00533", query=Query(type="accession", value="P00533"))


def test_set_sequence_computes_md5_and_length():
    rec = make_record()
    rec.set_sequence("MKTAYIAK", "uniprot_reviewed")
    assert rec.sequence.length == 8
    assert rec.sequence.source_tier == "uniprot_reviewed"
    assert len(rec.sequence.md5) == 32


def test_set_dna_computes_gc():
    rec = make_record()
    rec.set_dna("GGCCAT", "refseq:NM_005228")
    assert rec.dna.length == 6
    assert rec.dna.gc == 2 / 3
    assert rec.dna.source == "refseq:NM_005228"


def test_group_key_prefers_standard_localization():
    rec = make_record()
    rec.localization.standard = "cell membrane"
    rec.localization.predicted = "nucleus"
    assert rec.group_key() == "cell membrane"
    rec2 = make_record()
    rec2.localization.predicted = "secreted"
    assert rec2.group_key() == "secreted"


def test_provenance_is_idempotent_per_source():
    rec = make_record()
    rec.add_provenance(ProvenanceEntry(source="uniprot", status="ok"))
    rec.add_provenance(ProvenanceEntry(source="uniprot", status="error", error="x"))
    rec.add_provenance(ProvenanceEntry(source="kegg", status="ok"))
    assert [p.source for p in rec.provenance] == ["uniprot", "kegg"]
    assert rec.provenance_status("uniprot") == "error"
    assert rec.provenance_status("missing") is None


def test_json_roundtrip():
    rec = make_record()
    rec.set_sequence("MKTAYIAK")
    rec.protein_name = "Epidermal growth factor receptor"
    rec.add_provenance(ProvenanceEntry(source="uniprot", status="ok"))
    clone = ProteinRecord.from_json(rec.to_json())
    assert clone.record_id == rec.record_id
    assert clone.sequence.seq == rec.sequence.seq
    assert clone.protein_name == rec.protein_name
    assert clone.provenance[0].status == "ok"
