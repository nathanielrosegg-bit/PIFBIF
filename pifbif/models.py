"""PIFBIF data model (pydantic v2).

The ProteinRecord is the single machine-readable object that everything
produces and consumes. See docs/architecture.md §3 for the full design.
"""

from __future__ import annotations

import hashlib
from datetime import UTC, datetime
from typing import Any, Literal

from pydantic import BaseModel, Field

RECORD_SCHEMA_VERSION = "1.0"


def _utcnow() -> datetime:
    return datetime.now(UTC)


# ---------------------------------------------------------------------------
# Identity
# ---------------------------------------------------------------------------

class Query(BaseModel):
    """The user's original query, verbatim."""

    type: Literal["accession", "gene", "organism", "file", "ncbi_protein"]
    value: str
    organism: str | None = None  # taxon id or scientific name


class Organism(BaseModel):
    taxon_id: int | None = None
    scientific_name: str | None = None
    common_name: str | None = None
    kingdom: str | None = None
    rank: str | None = None  # NCBI Taxonomy rank (species, genus, ...)
    lineage: list[str] | None = None  # full lineage, root -> species


class Gene(BaseModel):
    primary: str | None = None
    synonyms: list[str] = Field(default_factory=list)


class Accessions(BaseModel):
    uniprot: str | None = None
    pdb: list[str] = Field(default_factory=list)
    refseq: str | None = None
    other: dict[str, str] = Field(default_factory=dict)


# ---------------------------------------------------------------------------
# Sequence
# ---------------------------------------------------------------------------

SourceTier = Literal[
    "uniprot_reviewed",
    "uniprot_unreviewed",
    "uniref90",
    "uniref50",
    "uniparc",
    "ncbi",
    "file",
]


class Sequence(BaseModel):
    seq: str = ""
    length: int = 0
    md5: str = ""
    source_tier: SourceTier | None = None


class Dna(BaseModel):
    """CDS nucleotide sequence (from UniProt CDS feature / GenBank)."""

    seq: str = ""
    length: int = 0
    gc: float | None = None
    codon_usage: dict[str, float] = Field(default_factory=dict)
    source: str | None = None


# ---------------------------------------------------------------------------
# Localization / secretion
# ---------------------------------------------------------------------------

class Localization(BaseModel):
    """standard = UniProt (curated); predicted = DeepLoc 2.1 (additional)."""

    standard: str | None = None
    predicted: str | None = None

    @property
    def effective(self) -> str | None:
        return self.standard or self.predicted


class SignalPeptide(BaseModel):
    """SignalP 6.0 output."""

    present: bool = False
    position: int | None = None
    type: str | None = None  # e.g. Sec/SPI, Sec/SPII, Tat/SPI


# ---------------------------------------------------------------------------
# Annotations
# ---------------------------------------------------------------------------

class FunctionAnnotation(BaseModel):
    go_id: str | None = None
    term: str | None = None
    category: str | None = None  # MF | CC | BP
    description: str | None = None
    source: str = "uniprot"
    fetched_at: datetime | None = None


class SubcellularLocation(BaseModel):
    location: str
    evidence: str | None = None
    source: str = "uniprot"
    fetched_at: datetime | None = None


class Domain(BaseModel):
    id: str
    name: str
    start: int | None = None
    end: int | None = None
    method: str | None = None
    database: str | None = None  # interpro | pfam
    evalue: float | None = None
    source: str = "interpro"
    fetched_at: datetime | None = None


class Ptm(BaseModel):
    type: str
    description: str | None = None
    position: str | None = None
    pmids: list[str] = Field(default_factory=list)  # literature citations (PubMed evidence)
    evidence: list[str] = Field(default_factory=list)  # ECO codes / xrefs when not citation-backed
    source: str = "uniprot"
    fetched_at: datetime | None = None


class Topology(BaseModel):
    """Membrane topology region (UniProt Transmembrane / Topological domain /
    Intramembrane features; 1-based inclusive)."""

    start: int | None = None
    end: int | None = None
    kind: str  # transmembrane | topological_domain | intramembrane
    side: str | None = None  # normalized: extracellular | cytoplasmic | lumen | periplasmic
    description: str | None = None  # raw UniProt description ("Helical", "Extracellular")
    source: str = "uniprot"
    fetched_at: datetime | None = None


class Variant(BaseModel):
    position: str | None = None
    type: str | None = None
    description: str | None = None
    source: str = "uniprot"
    fetched_at: datetime | None = None


class Disease(BaseModel):
    id: str | None = None
    name: str | None = None
    description: str | None = None
    source: str = "uniprot"
    fetched_at: datetime | None = None


class DisorderRegion(BaseModel):
    """Intrinsically disordered region (MobiDB, 1-based inclusive)."""

    start: int
    end: int
    feature: str = "disorder"
    evidence: str | None = None  # curated | predicted | ...
    source: str | None = None  # annotation provider (uniprot, disprot, ...)
    fetched_at: datetime | None = None


# ---------------------------------------------------------------------------
# Interactions / enzyme / pathways / references
# ---------------------------------------------------------------------------

class Interaction(BaseModel):
    partner: str
    partner_name: str | None = None
    score: float | None = None
    evidence: str | None = None
    source: Literal["string", "pplm", "intact"] = "string"
    fetched_at: datetime | None = None


class KineticConstant(BaseModel):
    kcat: float | None = None
    kcat_unit: str | None = None
    km: float | None = None
    km_unit: str | None = None
    ph: float | None = None
    temperature: float | None = None  # K
    substrate: str | None = None
    organism: str | None = None
    reference: str | None = None
    source: str = "brenda"
    fetched_at: datetime | None = None


class Enzyme(BaseModel):
    ec: str | None = None
    reaction: str | None = None
    kegg_reaction: str | None = None
    kinetics: list[KineticConstant] = Field(default_factory=list)


class Pathway(BaseModel):
    id: str
    name: str | None = None
    database: str = "kegg"
    source: str = "kegg"
    fetched_at: datetime | None = None


class Reference(BaseModel):
    pmid: str | None = None
    doi: str | None = None
    title: str | None = None
    authors: list[str] = Field(default_factory=list)
    year: int | None = None
    journal: str | None = None
    citation: str | None = None
    source: str = "uniprot"
    fetched_at: datetime | None = None


# ---------------------------------------------------------------------------
# Structures (heavy chain outputs)
# ---------------------------------------------------------------------------

class MonomerStructure(BaseModel):
    path: str
    method: str = "boltz2"
    confidence: float | None = None
    created_at: datetime | None = None


class ComplexStructure(BaseModel):
    path: str
    partners: list[str] = Field(default_factory=list)
    score: float | None = None
    method: str = "haddock3"
    created_at: datetime | None = None


class StructuralHomolog(BaseModel):
    id: str
    similarity: float | None = None
    method: str = "foldseek"
    created_at: datetime | None = None


# ---------------------------------------------------------------------------
# Database structures / orthologs / drug targets (gather sources)
# ---------------------------------------------------------------------------

class AlphaFoldPrediction(BaseModel):
    """AlphaFold DB prediction metadata (files stay remote; URLs recorded)."""

    entry_id: str | None = None  # e.g. AF-P04637-F1
    model_entity_id: str | None = None
    version: int | None = None
    tool: str | None = None
    created: str | None = None  # modelCreatedDate
    plddt_mean: float | None = None  # globalMetricValue
    fraction_very_high: float | None = None
    fraction_confident: float | None = None
    fraction_low: float | None = None
    fraction_very_low: float | None = None
    gene: str | None = None
    tax_id: int | None = None
    organism: str | None = None
    reviewed: bool | None = None
    is_complex: bool | None = None
    chain_id: str | None = None
    pdb_url: str | None = None
    cif_url: str | None = None
    bcif_url: str | None = None
    pae_image_url: str | None = None
    plddt_doc_url: str | None = None
    pae_doc_url: str | None = None
    fetched_at: datetime | None = None


class PdbEntry(BaseModel):
    """One experimental PDB entry linked to the protein (RCSB or PDBe)."""

    pdb_id: str
    database: str = "rcsb"  # rcsb | pdbe
    title: str | None = None
    experimental_method: str | None = None
    resolution: float | None = None
    release_date: str | None = None
    deposition_date: str | None = None
    ligands: list[str] = Field(default_factory=list)
    coverage: float | None = None  # PDBe best-structure chain coverage
    chain_id: str | None = None
    unp_start: int | None = None
    unp_end: int | None = None
    url: str | None = None
    fetched_at: datetime | None = None


class Ortholog(BaseModel):
    """OMA ortholog group member."""

    omaid: str | None = None
    canonical_id: str | None = None
    species: str | None = None
    taxon_id: int | None = None
    oma_group: int | None = None
    hog_id: str | None = None
    sequence_length: int | None = None
    fetched_at: datetime | None = None


class DrugMechanism(BaseModel):
    molecule_chembl_id: str | None = None
    max_phase: float | None = None
    mechanism_of_action: str | None = None
    action_type: str | None = None
    pubmed_refs: list[str] = Field(default_factory=list)


class DrugTarget(BaseModel):
    """ChEMBL drug target + mechanism-of-action data."""

    chembl_id: str | None = None
    name: str | None = None
    target_type: str | None = None
    organism: str | None = None
    mechanisms: list[DrugMechanism] = Field(default_factory=list)
    fetched_at: datetime | None = None


# ---------------------------------------------------------------------------
# Analysis (light tier)
# ---------------------------------------------------------------------------

class SequenceStats(BaseModel):
    length: int = 0
    molecular_weight: float | None = None
    pi: float | None = None
    aa_composition: dict[str, float] = Field(default_factory=dict)


class DnaStats(BaseModel):
    length: int = 0
    gc: float | None = None
    codon_usage: dict[str, float] = Field(default_factory=dict)


class GoSummary(BaseModel):
    top_terms: list[dict[str, Any]] = Field(default_factory=list)
    counts: dict[str, int] = Field(default_factory=dict)  # by category


class DomainSummary(BaseModel):
    count: int = 0
    top: list[dict[str, Any]] = Field(default_factory=list)


class InteractionSummary(BaseModel):
    count: int = 0
    top: list[dict[str, Any]] = Field(default_factory=list)


class EnzymeSummary(BaseModel):
    ec: str | None = None
    pathway_count: int = 0
    kinetic_count: int = 0


class AnalysisSummary(BaseModel):
    sequence_stats: SequenceStats | None = None
    dna_stats: DnaStats | None = None
    go_summary: GoSummary | None = None
    domain_summary: DomainSummary | None = None
    interaction_summary: InteractionSummary | None = None
    enzyme_summary: EnzymeSummary | None = None
    completeness: float | None = None
    notes: list[str] = Field(default_factory=list)


# ---------------------------------------------------------------------------
# Provenance / meta
# ---------------------------------------------------------------------------

ProvenanceStatus = Literal["ok", "error", "skipped"]


class ProvenanceEntry(BaseModel):
    source: str
    status: ProvenanceStatus = "ok"
    url: str | None = None
    command: str | None = None
    version: str | None = None
    fetched_at: datetime | None = None
    raw_hash: str | None = None
    duration: float | None = None
    error: str | None = None
    env_fingerprint: str | None = None


class Meta(BaseModel):
    record_version: str = RECORD_SCHEMA_VERSION
    created_at: datetime = Field(default_factory=_utcnow)
    pifbif_version: str = "0.1.0"


# ---------------------------------------------------------------------------
# The record
# ---------------------------------------------------------------------------

class ProteinRecord(BaseModel):
    """The complete, machine-readable protein knowledge record."""

    record_id: str
    query: Query
    protein_name: str | None = None
    organism: Organism = Field(default_factory=Organism)
    gene: Gene = Field(default_factory=Gene)
    accessions: Accessions = Field(default_factory=Accessions)
    sequence: Sequence = Field(default_factory=Sequence)
    dna: Dna = Field(default_factory=Dna)
    localization: Localization = Field(default_factory=Localization)
    membrane_type: str | None = None  # DeepLoc: transmembrane|peripheral|lipid-anchored|soluble
    signal_peptide: SignalPeptide | None = None
    flags: dict[str, Any] = Field(default_factory=dict)  # grouping flags (e.g. loc)
    interpro_summary: dict[str, Any] | None = None  # member-db counts from InterPro
    function: list[FunctionAnnotation] = Field(default_factory=list)
    subcellular_location: list[SubcellularLocation] = Field(default_factory=list)
    domains: list[Domain] = Field(default_factory=list)
    ptms: list[Ptm] = Field(default_factory=list)
    topology: list[Topology] = Field(default_factory=list)
    variants: list[Variant] = Field(default_factory=list)
    disease: list[Disease] = Field(default_factory=list)
    interactions: list[Interaction] = Field(default_factory=list)
    enzyme: Enzyme = Field(default_factory=Enzyme)
    pathways: list[Pathway] = Field(default_factory=list)
    references: list[Reference] = Field(default_factory=list)
    monomers: list[MonomerStructure] = Field(default_factory=list)
    complexes: list[ComplexStructure] = Field(default_factory=list)
    structural_homologs: list[StructuralHomolog] = Field(default_factory=list)
    # Gather-source data (key-free databases; see docs/databases.md)
    alphafold: AlphaFoldPrediction | None = None
    pdb_entries: list[PdbEntry] = Field(default_factory=list)
    orthologs: list[Ortholog] = Field(default_factory=list)
    disorder: list[DisorderRegion] = Field(default_factory=list)
    drug_targets: list[DrugTarget] = Field(default_factory=list)
    artifacts: dict[str, list[str]] = Field(default_factory=dict)
    analysis: AnalysisSummary = Field(default_factory=AnalysisSummary)
    provenance: list[ProvenanceEntry] = Field(default_factory=list)
    meta: Meta = Field(default_factory=Meta)

    # -- serialization -----------------------------------------------------

    def to_json(self, indent: int = 2) -> str:
        return self.model_dump_json(indent=indent)

    @classmethod
    def from_json(cls, payload: str | bytes) -> ProteinRecord:
        return cls.model_validate_json(payload)

    # -- identity helpers ---------------------------------------------------

    def set_sequence(self, seq: str, source_tier: SourceTier | None = None) -> None:
        self.sequence = Sequence(
            seq=seq,
            length=len(seq),
            md5=hashlib.md5(seq.encode()).hexdigest(),
            source_tier=source_tier,
        )

    def set_dna(self, seq: str, source: str | None = None) -> None:
        gc = None
        if seq:
            gc = (seq.count("G") + seq.count("C")) / len(seq)
        self.dna = Dna(seq=seq, length=len(seq), gc=gc, source=source)

    def add_provenance(self, entry: ProvenanceEntry) -> None:
        # Replace any existing entry for the same source (idempotent re-runs).
        self.provenance = [p for p in self.provenance if p.source != entry.source]
        self.provenance.append(entry)

    def provenance_status(self, source: str) -> ProvenanceStatus | None:
        for p in self.provenance:
            if p.source == source:
                return p.status
        return None

    def group_key(self) -> str | None:
        """v1 grouping key: localization (standard else predicted)."""
        return self.localization.effective
