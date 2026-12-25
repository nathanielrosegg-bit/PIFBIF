"""Offline tests for the fourteen key-free gather sources.

Each source plugin is exercised against a canned HTTP response routed by URL
substring through a fake ``requests.Session`` (no network, no conda). The
UniProt-anchor-style NCBI sources (clinvar, taxonomy) go through ``NcbiClient``
which builds its own session, so those two monkeypatch the ``NcbiClient``
symbol in their plugin module — the same offline pattern the suite already uses
for the uniprot anchor.

Covered per source: the record field(s) it populates, the ``PluginResult``
status/data, and (representatively) the 404 -> ``skipped`` degradation path and
the ``enabled()`` gating rules.
"""

from __future__ import annotations

import json

import pytest
import requests

from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import Accessions, Gene, Organism, ProteinRecord, Query
from pifbif.plugins.alphafold import AlphaFoldPlugin
from pifbif.plugins.base import PluginContext
from pifbif.plugins.chembl import ChembPlugin
from pifbif.plugins.clinvar import ClinvarPlugin
from pifbif.plugins.epmc import EpmcPlugin
from pifbif.plugins.hpa import HpaPlugin
from pifbif.plugins.intact import IntactPlugin
from pifbif.plugins.mobidb import MobidbPlugin
from pifbif.plugins.oma import OmaPlugin
from pifbif.plugins.openalex import OpenalexPlugin
from pifbif.plugins.pdb import PdbPlugin
from pifbif.plugins.pdbe import PdbePlugin
from pifbif.plugins.quickgo import QuickgoPlugin
from pifbif.plugins.reactome import ReactomePlugin
from pifbif.plugins.taxonomy import TaxonomyPlugin

ACC = "P04637"


@pytest.fixture
def isolated_dirs(tmp_path, monkeypatch):
    """Point cache/ and exports/ at a temp dir (AGENTS.md: no temp elsewhere)."""
    monkeypatch.setenv("PIFBIF_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setenv("PIFBIF_EXPORTS_DIR", str(tmp_path / "exports"))
    return tmp_path


# ---------------------------------------------------------------------------
# Fake HTTP layer
# ---------------------------------------------------------------------------

class FakeResponse:
    def __init__(self, status_code: int = 200, body: bytes | str = b"", headers=None):
        self.status_code = status_code
        self.content = body if isinstance(body, bytes) else body.encode()
        self.text = self.content.decode(errors="replace")
        self.headers = headers or {}

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code}", response=self)


class FakeSession:
    """Routes a URL substring -> canned response; records every call."""

    def __init__(self, routes):
        # routes: list of (url_substring, FakeResponse | callable(url)->FakeResponse)
        self.routes = routes
        self.calls: list[tuple[str, str]] = []
        self.headers: dict[str, str] = {}  # HttpClient sets User-Agent here

    def _match(self, url: str) -> FakeResponse:
        for sub, resp in self.routes:
            if sub in url:
                return resp(url) if callable(resp) else resp
        return FakeResponse(404, b'{"error":"no route for %s"}' % url.encode())

    def get(self, url, params=None, timeout=None):
        self.calls.append(("GET", url))
        return self._match(url)

    def post(self, url, json=None, params=None, timeout=None):
        self.calls.append(("POST", url))
        return self._match(url)


def _record(taxon: int = 9606, gene: str = "TP53", name: str = "Cellular tumor antigen p53",
            species: str = "Homo sapiens"):
    return ProteinRecord(
        record_id=ACC,
        query=Query(type="accession", value=ACC),
        protein_name=name,
        organism=Organism(taxon_id=taxon, scientific_name=species),
        gene=Gene(primary=gene),
        accessions=Accessions(uniprot=ACC),
    )


def _run(plugin, record, routes):
    cfg = Config.load()
    session = FakeSession(routes)
    http = HttpClient(cfg, session=session)
    ctx = PluginContext(cfg, http, record=record)
    result = plugin.run(record, ctx)
    return result, record


# ---------------------------------------------------------------------------
# alphafold
# ---------------------------------------------------------------------------

def test_alphafold_populates_prediction(isolated_dirs):
    body = json.dumps([{
        "entryId": f"AF-{ACC}-F1", "modelEntityId": ACC, "latestVersion": 6,
        "toolUsed": "AlphaFold v2.3", "modelCreatedDate": "2023-04-12",
        "globalMetricValue": 75.06, "fractionPlddtVeryHigh": 0.6,
        "fractionPlddtConfident": 0.2, "fractionPlddtLow": 0.1,
        "fractionPlddtVeryLow": 0.1, "gene": "TP53", "taxId": 9606,
        "organismScientificName": "Homo sapiens", "isUniProtReviewed": True,
        "isComplex": False, "chainId": ACC,
        "pdbUrl": "https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.pdb",
    }]).encode()
    result, rec = _run(
        AlphaFoldPlugin(), _record(),
        [(f"alphafold.ebi.ac.uk/api/prediction/{ACC}", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert rec.alphafold is not None
    assert rec.alphafold.entry_id == f"AF-{ACC}-F1"
    assert rec.alphafold.plddt_mean == 75.06
    assert rec.alphafold.pdb_url.endswith(".pdb")


def test_alphafold_404_is_skipped(isolated_dirs):
    result, rec = _run(AlphaFoldPlugin(), _record(), [])  # no route -> 404
    assert result.status == "skipped"
    assert rec.alphafold is None


# ---------------------------------------------------------------------------
# pdb (RCSB: POST search + GET entry)
# ---------------------------------------------------------------------------

def test_pdb_search_and_entry(isolated_dirs):
    search = json.dumps({"total_count": 1, "result_set": [{"identifier": "1abc"}]}).encode()
    entry = json.dumps({
        "struct": {"title": "Test structure"},
        "rcsb_entry_info": {"experimental_method": "X-ray",
                            "resolution_combined": [1.5],
                            "nonpolymer_bound_components": ["ATP", "MG"]},
        "rcsb_accession_info": {"initial_release_date": "2020-01-01",
                                "deposit_date": "2019-01-01"},
    }).encode()
    result, rec = _run(
        PdbPlugin(), _record(),
        [("search.rcsb.org", FakeResponse(200, search)),
         ("data.rcsb.org/rest/v1/core/entry/1ABC", FakeResponse(200, entry))],
    )
    assert result.status == "ok"
    assert result.data["pdb_total"] == 1
    assert len(rec.pdb_entries) == 1
    e = rec.pdb_entries[0]
    assert e.pdb_id == "1ABC" and e.database == "rcsb"
    assert e.experimental_method == "X-ray" and e.resolution == 1.5
    assert e.ligands == ["ATP", "MG"]


def test_pdb_no_results(isolated_dirs):
    result, rec = _run(
        PdbPlugin(), _record(),
        [("search.rcsb.org", FakeResponse(200, json.dumps(
            {"total_count": 0, "result_set": []}).encode()))],
    )
    assert result.status == "ok"
    assert rec.pdb_entries == []


def test_pdb_204_empty_body_is_not_error(isolated_dirs):
    # RCSB returns HTTP 204 No Content (empty body) for zero-match queries;
    # the plugin must degrade cleanly instead of raising JSONDecodeError.
    result, rec = _run(
        PdbPlugin(), _record(),
        [("search.rcsb.org", FakeResponse(204, b""))],
    )
    assert result.status == "ok"
    assert result.data["pdb_total"] == 0
    assert rec.pdb_entries == []


# ---------------------------------------------------------------------------
# pdbe
# ---------------------------------------------------------------------------

def test_pdbe_best_structures(isolated_dirs):
    body = json.dumps({ACC: [
        {"pdb_id": "1abc", "chain_id": "A", "coverage": 0.95,
         "experimental_method": "X-ray", "resolution": 1.5,
         "unp_start": 1, "unp_end": 100},
    ]}).encode()
    result, rec = _run(
        PdbePlugin(), _record(),
        [(f"pdbe/api/mappings/best_structures/{ACC}", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert len(rec.pdb_entries) == 1
    assert rec.pdb_entries[0].database == "pdbe"
    assert rec.pdb_entries[0].coverage == 0.95


def test_pdbe_404_is_skipped(isolated_dirs):
    result, rec = _run(PdbePlugin(), _record(), [])
    assert result.status == "skipped"
    assert rec.pdb_entries == []


# ---------------------------------------------------------------------------
# mobidb
# ---------------------------------------------------------------------------

def test_mobidb_disorder_only(isolated_dirs):
    body = json.dumps({"annotations": [
        {"feature": "disorder", "start": 1, "end": 15, "evidence": "curated",
         "source": "uniprot"},
        {"feature": "domain", "start": 100, "end": 200},  # ignored
    ]}).encode()
    result, rec = _run(
        MobidbPlugin(), _record(),
        [(f"mobidb.org/api/v1/protein/{ACC}/features", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert result.data["disorder_regions"] == 1
    assert rec.disorder[0].start == 1 and rec.disorder[0].end == 15


# ---------------------------------------------------------------------------
# oma
# ---------------------------------------------------------------------------

def test_oma_orthologs(isolated_dirs):
    body = json.dumps([{
        "omaid": "ACTTE20737", "canonicalid": "ACTTE20737",
        "species": {"species": "Actinia tenebrosa", "taxon_id": 45351},
        "oma_group": 1, "oma_hog_id": "H1234", "sequence_length": 393,
    }]).encode()
    result, rec = _run(
        OmaPlugin(), _record(),
        [(f"omabrowser.org/api/protein/{ACC}/orthologs/", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert len(rec.orthologs) == 1
    assert rec.orthologs[0].species == "Actinia tenebrosa"
    assert rec.orthologs[0].taxon_id == 45351


# ---------------------------------------------------------------------------
# intact (MITAB text)
# ---------------------------------------------------------------------------

def test_intact_mitab_interaction(isolated_dirs):
    mitab = (
        b"uniprotkb:P04637\tuniprotkb:Q00987\t\t\tMDM2\t\t\t\t\t"
        b"physical association\tintact\tEBI-12345\t0.45\n"
    )
    result, rec = _run(
        IntactPlugin(), _record(),
        [(f"psicquic/intact/webservices/current/search/query/{ACC}",
          FakeResponse(200, mitab))],
    )
    assert result.status == "ok"
    assert len(rec.interactions) == 1
    i = rec.interactions[0]
    assert i.partner == "Q00987" and i.partner_name == "MDM2"
    assert i.source == "intact" and i.score == 0.45


# ---------------------------------------------------------------------------
# reactome (via UniProt Reactome xrefs)
# ---------------------------------------------------------------------------

def test_reactome_pathways_from_xrefs(isolated_dirs):
    body = json.dumps({"uniProtKBCrossReferences": [
        {"database": "Reactome", "id": "R-HSA-111448",
         "properties": [{"key": "PathwayName",
                         "value": "Activation of NOXA and translocation"}]},
        {"database": "GO", "id": "GO:1"},  # ignored
    ]}).encode()
    result, rec = _run(
        ReactomePlugin(), _record(),
        [(f"rest.uniprot.org/uniprotkb/{ACC}.json", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert len(rec.pathways) == 1
    assert rec.pathways[0].id == "R-HSA-111448"
    assert rec.pathways[0].database == "reactome"
    assert rec.pathways[0].name == "Activation of NOXA and translocation"


# ---------------------------------------------------------------------------
# quickgo
# ---------------------------------------------------------------------------

def test_quickgo_annotations(isolated_dirs):
    body = json.dumps({
        "results": [
            {"goId": "GO:1", "goName": "apoptotic process", "goAspect": "P",
             "evidenceCode": "IEA", "assignedBy": "UniProt", "qualifier": None},
        ],
        "numberOfHits": 1,
    }).encode()
    result, rec = _run(
        QuickgoPlugin(), _record(),
        [("QuickGO/services/annotation/search", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert result.data["quickgo_terms_added"] == 1
    assert rec.function[0].go_id == "GO:1"
    assert rec.function[0].category == "BP"
    assert rec.function[0].source == "quickgo"


def test_quickgo_dedupes_existing(isolated_dirs):
    rec = _record()
    from pifbif.models import FunctionAnnotation
    rec.function.append(FunctionAnnotation(go_id="GO:1", source="uniprot"))
    body = json.dumps({"results": [
        {"goId": "GO:1", "goName": "dup", "goAspect": "P"},  # already present
        {"goId": "GO:2", "goName": "new", "goAspect": "F"},
    ], "numberOfHits": 2}).encode()
    result, rec = _run(
        QuickgoPlugin(), rec,
        [("QuickGO/services/annotation/search", FakeResponse(200, body))],
    )
    assert result.data["quickgo_terms_added"] == 1  # only GO:2 added


# ---------------------------------------------------------------------------
# clinvar (NcbiClient: esearch + esummary)
# ---------------------------------------------------------------------------

def test_clinvar_variants_and_diseases(isolated_dirs, monkeypatch):
    import pifbif.plugins.clinvar as clinvar_mod

    class FakeNcbi:
        def __init__(self, config, session=None):
            pass

        def esearch(self, db, term, retmax=5):
            return ["100", "200"]

        def esummary(self, db, ids):
            return {
                "uids": ["100", "200"],
                "100": {
                    "title": "NM_000546.6(TP53):c.123A>G",
                    "obj_type": "single nucleotide variant",
                    "accession": "VCV000001",
                    "protein_change": "p.E41K",
                    "germline_classification": {
                        "description": "Pathogenic",
                        "trait_set": [{"trait_name": "Li-Fraumeni syndrome", "id": 123}],
                    },
                },
                "200": {"title": "NM_000546.6(TP53):c.456T>C",
                        "germline_classification": {"description": "Benign"}},
            }

    monkeypatch.setattr(clinvar_mod, "NcbiClient", FakeNcbi)
    result, rec = _run(ClinvarPlugin(), _record(), [])
    assert result.status == "ok"
    assert len(rec.variants) == 2
    assert rec.variants[0].source == "clinvar"
    assert any(d.source == "clinvar" for d in rec.disease)
    assert any(d.name == "Li-Fraumeni syndrome" for d in rec.disease)


def test_clinvar_no_hits(isolated_dirs, monkeypatch):
    import pifbif.plugins.clinvar as clinvar_mod

    class FakeNcbi:
        def __init__(self, config, session=None):
            pass

        def esearch(self, db, term, retmax=5):
            return []

    monkeypatch.setattr(clinvar_mod, "NcbiClient", FakeNcbi)
    result, rec = _run(ClinvarPlugin(), _record(), [])
    assert result.status == "ok"
    assert rec.variants == []


# ---------------------------------------------------------------------------
# taxonomy (NcbiClient: efetch XML)
# ---------------------------------------------------------------------------

TAXONOMY_XML = (
    b"<TaxaSet><Taxon><TaxId>9606</TaxId>"
    b"<ScientificName>Homo sapiens</ScientificName><Rank>species</Rank>"
    b"<LineageEx>"
    b"<Taxon><ScientificName>cellular organisms</ScientificName><Rank>no rank</Rank></Taxon>"
    b"<Taxon><ScientificName>Eukaryota</ScientificName><Rank>superkingdom</Rank></Taxon>"
    b"</LineageEx></Taxon></TaxaSet>"
)


def test_taxonomy_lineage_and_rank(isolated_dirs, monkeypatch):
    import pifbif.plugins.taxonomy as taxonomy_mod

    class FakeNcbi:
        def __init__(self, config, session=None):
            pass

        def efetch(self, db, ids, rettype="gb", retmode="text"):
            return TAXONOMY_XML.decode()

    monkeypatch.setattr(taxonomy_mod, "NcbiClient", FakeNcbi)
    result, rec = _run(TaxonomyPlugin(), _record(), [])
    assert result.status == "ok"
    assert rec.organism.rank == "species"
    assert rec.organism.kingdom == "Eukaryota"
    assert rec.organism.lineage == ["cellular organisms", "Eukaryota"]


def test_taxonomy_disabled(isolated_dirs):
    cfg = Config.load()
    cfg.sources.taxonomy.enabled = False
    plugin = TaxonomyPlugin()
    http = HttpClient(cfg, session=FakeSession([]))
    ctx = PluginContext(cfg, http, record=_record())
    assert plugin.enabled(ctx) is False


# ---------------------------------------------------------------------------
# epmc
# ---------------------------------------------------------------------------

def test_epmc_references(isolated_dirs):
    body = json.dumps({
        "resultList": {"result": [
            {"pmid": "123", "doi": "10.1/x", "title": "T", "authorString": "A, B",
             "pubYear": "2020", "journalTitle": "J"},
        ]},
        "hitCount": 1,
    }).encode()
    result, rec = _run(
        EpmcPlugin(), _record(),
        [("europepmc/webservices/rest/search", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert len(rec.references) == 1
    r = rec.references[0]
    assert r.pmid == "123" and r.source == "epmc" and r.year == 2020
    assert r.authors == ["A", "B"]


# ---------------------------------------------------------------------------
# openalex
# ---------------------------------------------------------------------------

def test_openalex_references(isolated_dirs):
    body = json.dumps({
        "results": [{
            "doi": "https://doi.org/10.1/x", "title": "T",
            "authorships": [{"author": {"display_name": "A"}}],
            "publication_year": 2021, "cited_by_count": 5,
            "primary_location": {"source": {"display_name": "J"}},
        }],
        "meta": {"count": 1},
    }).encode()
    result, rec = _run(
        OpenalexPlugin(), _record(),
        [("api.openalex.org/works", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert len(rec.references) == 1
    r = rec.references[0]
    assert r.doi == "10.1/x" and r.source == "openalex"
    assert r.citation == "cited by 5" and r.journal == "J"


# ---------------------------------------------------------------------------
# hpa (human-gated)
# ---------------------------------------------------------------------------

def test_hpa_location_and_disease(isolated_dirs):
    body = json.dumps([{
        "Uniprot": [ACC], "Gene": "TP53",
        "Subcellular main location": ["Nucleoplasm"],
        "Subcellular additional location": ["Vesicles"],
        "Disease involvement": ["Li-Fraumeni syndrome"],
        "Protein class": ["Cancer-related genes"],
    }]).encode()
    result, rec = _run(
        HpaPlugin(), _record(),
        [(f"proteinatlas.org/search/{ACC}", FakeResponse(200, body))],
    )
    assert result.status == "ok"
    assert result.data["hpa_locations"] == 2
    locs = {s.location for s in rec.subcellular_location}
    assert locs == {"Nucleoplasm", "Vesicles"}
    assert any(d.name == "Li-Fraumeni syndrome" and d.source == "hpa"
               for d in rec.disease)


def test_hpa_gated_to_human(isolated_dirs):
    plugin = HpaPlugin()
    cfg = Config.load()
    http = HttpClient(cfg, session=FakeSession([]))
    # human -> enabled
    ctx_h = PluginContext(cfg, http, record=_record(taxon=9606))
    assert plugin.enabled(ctx_h) is True
    # non-human -> disabled
    ctx_m = PluginContext(cfg, http, record=_record(taxon=10090, name="Trp53",
                                                    species="Mus musculus"))
    assert plugin.enabled(ctx_m) is False


# ---------------------------------------------------------------------------
# chembl (target.json + mechanism.json)
# ---------------------------------------------------------------------------

def test_chembl_drug_targets(isolated_dirs):
    targets = json.dumps({
        "targets": [{
            "target_chembl_id": "CHEMBL4096",
            "pref_name": "Cellular tumor antigen p53",
            "target_type": "SINGLE PROTEIN", "organism": "Homo sapiens",
            "target_components": [{"relationship": "H"}],
        }],
        "page_meta": {"total_count": 1},
    }).encode()
    mechanisms = json.dumps({"mechanisms": [{
        "molecule_chembl_id": "CHEMBL2108585", "max_phase": 2,
        "mechanism_of_action": "Inhibitor", "action_type": "INHIBITOR",
        "mechanism_refs": [{"ref_type": "PubMed", "ref_id": "123"}],
    }]}).encode()
    result, rec = _run(
        ChembPlugin(), _record(),
        [("chembl/api/data/target.json", FakeResponse(200, targets)),
         ("chembl/api/data/mechanism.json", FakeResponse(200, mechanisms))],
    )
    assert result.status == "ok"
    assert len(rec.drug_targets) == 1
    t = rec.drug_targets[0]
    assert t.chembl_id == "CHEMBL4096" and t.name == "Cellular tumor antigen p53"
    assert len(t.mechanisms) == 1
    assert t.mechanisms[0].molecule_chembl_id == "CHEMBL2108585"
    assert t.mechanisms[0].pubmed_refs == ["123"]
