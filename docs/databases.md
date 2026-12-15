# External Databases with Public APIs

Reference list of external databases PIFBIF can pull data from. Only databases that expose a
public programmatic interface (REST / GraphQL / web service) are included.

> Verify each API base URL and auth model before wiring up a plugin — endpoints, rate limits,
> and token requirements change over time.

## Contents

- [Proteins & Structures](#proteins--structures)
- [Proteomics (MS data)](#proteomics-mass-spectrometry-data)
- [Enzymes & Metabolism](#enzymes--metabolism)
- [Metabolomics & Small Molecules](#metabolomics--small-molecules)
- [Pathways](#pathways)
- [Genomics & Transcriptomics](#genomics--transcriptomics)
- [Plants](#plants)
- [Protein Interactions](#protein-interactions)
- [Disease, Drugs & Pharmacogenomics](#disease-drugs--pharmacogenomics)
- [Evolution & Phylogenetics](#evolution--phylogenetics)

---

## Proteins & Structures

| Database | Description | API |
|---|---|---|
| UniProt | Canonical protein sequences + curated annotations (function, domains, PTMs, disease, variants). Includes UniRef, UniParc, UniAlign | `https://rest.uniprot.org/` (REST) |
| AlphaFold Protein Structure DB | Predicted 3D structures for ~200M+ proteins | `https://alphafold.ebi.ac.uk/api/` (REST) |
| RCSB PDB | Experimental 3D structures (X-ray, cryo-EM, NMR) | `https://data.rcsb.org/rest/v1/` (REST) + `https://search.rcsb.org/rcsbsearch/v2/query` (GraphQL) |
| PDBe (EBI) | PDB + EMDB data with interaction/mapping annotations | `https://www.ebi.ac.uk/pdbe/api/pdbe/` (REST) |
| EMDB | Cryo-EM maps | via PDBe / EBI REST |
| SWISS-MODEL | Homology modelling server (also a structure service) | `https://swissmodel.expasy.org/rest/` (REST) |
| InterPro | Integrated protein signatures (Pfam, PROSITE, SMART, ...), function, domains | `https://www.ebi.ac.uk/interpro/api/` (REST) |
| Pfam | Protein families & domain HMMs | `https://www.ebi.ac.uk/pfam/api/` (REST) |
| CATH | Hierarchical protein domain architecture | `https://www.cathdb.info/` (web service) |
| TIGRFAMs | Curated protein families (microbial focus) | `https://www.tigr.org/TIGRFAMS/` (web service) |
| DisProt | Disordered / intrinsically dynamic proteins | `https://www.disprot.org/` (REST) |
| IUPHAR/BPS Guide to PHARMACOLOGY | Standardized drug-target data (receptors, ion channels, GPCRs) | `https://www.guidetopharmacology.org/` (REST) |

## Proteomics (Mass Spectrometry Data)

| Database | Description | API |
|---|---|---|
| PRIDE Archive | Largest open proteomics dataset repository (MS runs, identifications) | `https://www.ebi.ac.uk/pridesr/ws/` (REST) |
| ProteomicsDB | Indexed, cross-referenced peptide/protein identifications across studies | `https://proteomics.uzh.ch/proteomicsdb/` (REST) |
| MassIVE | Mass-spectrometry repository (proteomics + metabolomics) | `https://massive.ucsd.edu/ProteoICS/RESTful/` (REST) |
| MS-RRDB | Mass-spectrometry data repository (metabolomics) | `https://ms-rrdb.sbs.ntu.edu.sg/` (REST) |
| MetaboLights (EBI) | Metabolomics experiments, spectra, processing | `https://www.ebi.ac.uk/metabolights/ws/` (REST) |
| GNPS | MS/MS spectral matching, molecular networking, spectral libraries | `https://gnps2.ucsd.edu/` (API) |
| MZCloud | Cloud LC-MS data repository (raw + processed) | `https://www.mzcloud.org/` (API) |

## Enzymes & Metabolism

| Database | Description | API |
|---|---|---|
| BRENDA | Comprehensive enzyme data (kinetics kcat/Km, substrates, cofactors, pH/optima) | `https://www.brenda-enzymes.org/api/` (token-based REST) |
| KEGG | Pathways, genes, compounds, reactions, enzymes, drugs (incl. KEGG Plants) | `https://rest.kegg.jp/` (REST) |
| MetaCyc / BioCyc | Curated metabolic pathways in genome context (EcoCyc, PlantCyc, PathoCyc, ...) | `https://biocyc.org/` (REST) |
| Pathways by Metanion (SMRY) | Metabolic network analysis & pathway mapping | `https://pathwaysby.metanion.com/` (web service) |
| MIntNeT | In-silico metabolic network reconstruction & gap-filling | `https://mintnet.net/` (web service) |
| BiGG Models | Genome-scale metabolic models (GEMs) | `https://biggmodels.com/api/` (REST) |

## Metabolomics & Small Molecules

| Database | Description | API |
|---|---|---|
| HMDB (Human Metabolome DB) | Human metabolites, concentrations, spectra, pathways | `https://hmdb.ca/rest/` (REST) |
| METLIN | Metabolite mass spectra, chemical properties, pathways | `https://metlin.eu/` (API) |
| MassBank | Open spectral library (MS, MS/MS, NMR, IR) | `https://massbank.opendata.org/` (REST) |
| ChEBI | Chemical entities: metabolites, drugs, compounds (IUPHAR/IUBMB) | `https://www.ebi.ac.uk/chebi/api/` (REST) |
| PubChem | Small molecules, bioactivity, safety, spectra (NIH) | `https://pubchem.ncbi.nlm.nih.gov/rest/pug/` (REST) |
| LipidMaps | Comprehensive lipid registry + structures | `https://www.lipidmaps.org/` (REST) |
| KNApSAcK | Natural products (structures, bioactivity) | `https://knapsack.ebi.ac.uk/` (REST) |
| SMPDB (Specialized Metabolites DB) | Specialized metabolic compounds, pathways | `https://smpdb.ca/` (REST) |
| ChEMBL | Bioactive drug-like compounds, targets, assays | `https://www.ebi.ac.uk/chembl/api/data/` (REST) |
| ZINC | Docking-ready / purchasable compound sets | `https://zinc14.docking.org/` + `https://zinc20.docking.org/` (API) |
| DrugBank | Comprehensive drug/compound database (licensed) | `https://www.drugbank.com/` (web service, license required) |
| NIST Chemistry WebBook | Spectra, thermochemistry, phase-change data | `https://webbook.nist.gov/` (query API) |
| EPA CompTox Chemistry Dashboard | Environmental/analytical chemistry data, physchem props | `https://comptox.epa.gov/dashboard-api/` (REST) |

## Pathways

| Database | Description | API |
|---|---|---|
| Reactome | Curated, peer-reviewed pathway & reaction data | `https://reactome.org/ContentService/` (REST) |
| WikiPathways | Community-curated, open pathways (SBGN/Reactome interop) | `https://www.wikipathways.org/bin/api/` (REST) |

> KEGG, MetaCyc/BioCyc, BiGG Models, Pathways by Metanion and MIntNeT also provide pathway data —
> see [Enzymes & Metabolism](#enzymes--metabolism).

## Genomics & Transcriptomics

| Database | Description | API |
|---|---|---|
| NCBI Entrez | Cross-database search/lookup (GenBank, RefSeq, GEO, OMIM, ClinVar, Taxonomy, SRA) | `https://eutils.ncbi.nlm.nih.gov/` (REST) |
| NCBI BLAST | Sequence alignment / homology search | `https://blast.ncbi.nlm.nih.gov/Blast.cgi` (REST) |
| NCBI SRA | Raw sequencing reads / experiments | via Entrez + `sra-tools` |
| NCBI Taxonomy | Species taxonomy / phylogenetic tree | via Entrez (`nuccore`/`tax`) |
| ENA (EBI) | Nucleotide sequence archive (reads, assemblies, genes) | `https://www.ebi.ac.uk/ena/` (REST) |
| Ensembl | Annotated vertebrate genomes (genes, variants, alignments) | `https://rest.ensembl.org/` (REST) |
| Ensembl Compara | Comparative genomics (orthologs, synteny, alignments) | `https://rest.ensembl.org/` (compara endpoints) |
| Gene Ontology (GO) | Standardized gene/protein function terms | `https://www.geneontology.org/` (REST / OBO-OWL) |
| BioMart (Ensembl) | Cross-dataset query engine (attributes/filters across datasets) | `https://www.ensembl.org/biomart/martservice/` (REST/query) |
| UCSC Genome Browser | Genome annotation, tracks, custom queries | `https://genome.ucsc.edu/` (REST API) |
| GTEx Portal | Human tissue transcriptomics (expression, eQTL) | `https://gtexportal.resthorus.io/` (REST) |
| GEO (NCBI) | Gene-expression / functional-genomics datasets | via Entrez |
| ArrayExpress (EBI) | High-throughput expression / epigenomics data | `https://www.ebi.ac.uk/arrayexpress/ws/` (REST) |
| ENCODE | Functional genomics (ChIP-seq, ATAC-seq, RNA-seq, ...) | `https://www.encodeproject.org/` (JSON/REST) |
| Roadmap Epigenomics | Epigenomic maps across cell types | `https://roadmap.ebi.ac.uk/` (REST) |

## Plants

| Database | Description | API |
|---|---|---|
| TAIR (The Arabidopsis Information Resource) | Primary resource for *Arabidopsis thaliana* (genes, markers, phenotypes) | `https://rest.tair.info/` (REST) |
| Ensembl Plants | Plant genome annotation & comparisons | `https://plants.ensembl.org/` (REST) |
| Gramene | Comparative plant genomics (model + crops) | `https://www.gramene.org/` (REST) |
| CYPBASE | Plant cytochrome P450 (CYP) enzyme registry | `https://cypbase.biofresh.com/` (web service) |
| PlantCyc | Plant metabolic pathways (BioCyc) | `https://biocyc.org/` (REST) |
| KEGG Plants | Plant-specific KEGG pathways / genes | `https://rest.kegg.jp/` (REST) |

## Protein Interactions

| Database | Description | API |
|---|---|---|
| STRING | Predicted PPIs for 100k+ organisms (confidence scores) | `https://string-db.org/api/` (REST) |
| IntAct | Curated, evidence-backed molecular interactions | `https://www.ebi.ac.uk/intact/ws/` (REST) |
| BioGRID | Aggregated interactome (HIs, assays, organisms) | `https://thebiogrid.org/REST/` (REST) |
| APD (Animal Protein Database) | Animal protein–protein interactions (curated) | `https://apd3.mbl.edu/` (web service) |

## Disease, Drugs & Pharmacogenomics

| Database | Description | API |
|---|---|---|
| OMIM | Inherited disease / gene–phenotype catalog | via NCBI Entrez |
| ClinVar | Genetic variants + phenotype / clinical significance | via NCBI Entrez |
| GWAS Catalog | Genome-wide association results (trait–variant) | `https://www.ebi.ac.uk/gwas/rest/` (REST) |
| Open Targets Platform | Drug–target–disease evidence integration | `https://api.platform.open-targets.org/api/v4/` (REST) |
| COSMIC | Somatic cancer mutations | `https://pro.cosmic.org/` (API) |
| DisGeNET | Disease–gene associations (integrated) | `https://www.disgenet.org/api/` (REST) |
| HPO (Human Phenotype Ontology) | Standardized clinical phenotypes | `https://hpo.jax.org/` (portal + API) |
| Orphanet | Rare diseases / orphan drugs | `https://www.orpha.net/` (REST) |
| CIViC | Community-curated cancer genomics knowledge | `https://civicdb.org/` (API) |
| GeneCards | Gene-centric disease / function (key required) | `https://www.genecards.org/` (API, key required) |
| GDC (NCI) / TCGA | Cancer genomics (whole-genome, RNA-seq, clinical) | `https://gdc.cancer.gov/` (REST) |

## Evolution & Phylogenetics

| Database | Description | API |
|---|---|---|
| TimeTree | Divergence-time estimates for clades | `https://timetree.org/` (web service) |
| OrthoDB | Ortholog groups (clade-specific) | `https://www.orthodb.org/` (web service) |
| EggNOG | Orthologs, phylogroups, functional enrichment | `https://www.eggNOG.org/` (web service) |
| OMA | One-to-many orthologs (paralog-aware) | `https://omabrowser.org/` (web service) |
