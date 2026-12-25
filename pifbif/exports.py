"""User-facing exports (exports/ only, per AGENTS.md).

Formats: json (canonical record), md (human summary), fasta (protein + CDS),
csv (flat field/value rows for spreadsheet/ML ingestion).
"""

from __future__ import annotations

from pathlib import Path

from pifbif.models import ProteinRecord

SUPPORTED_FORMATS = ("json", "md", "fasta", "csv")


def _slug(record: ProteinRecord) -> str:
    return record.record_id


def export_json(record: ProteinRecord, out_dir: Path) -> Path:
    path = out_dir / f"{_slug(record)}.json"
    path.write_text(record.to_json())
    return path


def export_fasta(record: ProteinRecord, out_dir: Path) -> Path:
    lines: list[str] = []
    if record.sequence.seq:
        header = record.protein_name or record.gene.primary or record.record_id
        lines.append(f">protein {record.record_id} {header} len={record.sequence.length}")
        lines.extend(_wrap(record.sequence.seq))
    if record.dna.seq:
        lines.append(f">cds {record.record_id} source={record.dna.source or 'unknown'}")
        lines.extend(_wrap(record.dna.seq))
    path = out_dir / f"{_slug(record)}.fasta"
    path.write_text("\n".join(lines) + "\n")
    return path


def _wrap(seq: str, width: int = 80) -> list[str]:
    return [seq[i : i + width] for i in range(0, len(seq), width)]


def export_markdown(record: ProteinRecord, out_dir: Path) -> Path:
    r = record
    lines: list[str] = []
    lines.append(f"# {r.protein_name or r.record_id}")
    lines.append("")
    lines.append(f"**Record:** `{r.record_id}`  ")
    lines.append(f"**Query:** `{r.query.type}` `{r.query.value}`  ")
    org = r.organism.scientific_name or "unknown"
    lines.append(f"**Organism:** {org} (taxon {r.organism.taxon_id or '?'})  ")
    gene = r.gene.primary or "?"
    lines.append(f"**Gene:** {gene}" + (f" (synonyms: {', '.join(r.gene.synonyms)})" if r.gene.synonyms else ""))
    accs = [f"UniProt {r.accessions.uniprot}"] if r.accessions.uniprot else []
    accs += [f"{k} {v}" for k, v in r.accessions.other.items()]
    if accs:
        lines.append(f"**Accessions:** {', '.join(accs)}")
    lines.append("")

    if r.sequence.seq:
        lines.append("## Sequence")
        lines.append(f"- length: {r.sequence.length}")
        lines.append(f"- source tier: {r.sequence.source_tier}")
        lines.append(f"- md5: `{r.sequence.md5}`")
        if r.analysis.sequence_stats:
            s = r.analysis.sequence_stats
            lines.append(f"- molecular weight: {s.molecular_weight} Da")
            lines.append(f"- pI (approx): {s.pi}")
        lines.append("")

    if r.dna.seq:
        lines.append("## CDS")
        lines.append(f"- length: {r.dna.length} bp, GC {r.dna.gc:.3f}" if r.dna.gc is not None else f"- length: {r.dna.length} bp")
        lines.append(f"- source: {r.dna.source}")
        lines.append("")

    loc = r.localization.effective
    if loc:
        lines.append("## Localization")
        lines.append(f"- standard (UniProt): {r.localization.standard or '—'}")
        lines.append(f"- predicted: {r.localization.predicted or '—'}")
        if r.membrane_type:
            lines.append(f"- membrane type: {r.membrane_type}")
        if r.signal_peptide:
            sp = r.signal_peptide
            lines.append(f"- signal peptide: {'yes' if sp.present else 'no'}" + (f" at {sp.position}" if sp.position else ""))
        lines.append("")

    if r.function:
        lines.append("## Function")
        for f in r.function[:20]:
            cat = f"[{f.category}] " if f.category else ""
            lines.append(f"- {cat}{f.term or f.description or f.go_id}")
        if len(r.function) > 20:
            lines.append(f"- … and {len(r.function) - 20} more")
        lines.append("")

    if r.subcellular_location:
        lines.append("## Subcellular location")
        for s in r.subcellular_location:
            lines.append(f"- {s.location}")
        lines.append("")

    if r.domains:
        lines.append("## Domains")
        lines.append("| id | name | start | end | database | evalue |")
        lines.append("|---|---|---|---|---|---|")
        for d in r.domains[:50]:
            lines.append(
                f"| {d.id} | {d.name} | {d.start or '?'} | {d.end or '?'} | {d.database} | {d.evalue if d.evalue is not None else '?'} |"
            )
        if len(r.domains) > 50:
            lines.append(f"\n… and {len(r.domains) - 50} more")
        lines.append("")

    if r.topology:
        lines.append("## Membrane topology")
        lines.append("| kind | side | start | end | description |")
        lines.append("|---|---|---|---|---|")
        for t in r.topology[:20]:
            lines.append(
                f"| {t.kind} | {t.side or '?'} | {t.start or '?'} | {t.end or '?'} | {t.description or ''} |"
            )
        lines.append("")

    if r.ptms:
        lines.append("## PTMs")
        for p in r.ptms[:20]:
            pos = f" @{p.position}" if p.position else ""
            cites = f" [PMID: {', '.join(p.pmids)}]" if p.pmids else ""
            if not p.pmids and p.evidence:
                cites = f" [{', '.join(p.evidence[:2])}]"  # non-citation provenance
            lines.append(f"- {p.type}{pos}: {p.description or ''}{cites}")
        lines.append("")

    if r.variants:
        lines.append("## Variants")
        for v in r.variants[:20]:
            lines.append(f"- {v.position or '?'} {v.type or ''}: {v.description or ''}")
        lines.append("")

    if r.disease:
        lines.append("## Disease")
        for d in r.disease:
            lines.append(f"- {d.name or d.id or '?'}: {d.description or ''}")
        lines.append("")

    if r.interactions:
        lines.append("## Interactions")
        lines.append("| partner | name | score | source |")
        lines.append("|---|---|---|---|")
        for i in r.interactions[:30]:
            lines.append(f"| {i.partner} | {i.partner_name or '?'} | {i.score if i.score is not None else '?'} | {i.source} |")
        lines.append("")

    if r.enzyme.ec or r.pathways or r.enzyme.kinetics:
        lines.append("## Enzyme / pathways")
        if r.enzyme.ec:
            lines.append(f"- EC: {r.enzyme.ec}")
        if r.enzyme.kegg_reaction:
            lines.append(f"- KEGG reaction: {r.enzyme.kegg_reaction}")
        if r.pathways:
            lines.append("- pathways:")
            for p in r.pathways:
                lines.append(f"  - {p.id} {p.name or ''}".rstrip())
        if r.enzyme.kinetics:
            lines.append("- kinetics:")
            for k in r.enzyme.kinetics[:10]:
                parts = []
                if k.kcat is not None:
                    parts.append(f"kcat={k.kcat} {k.kcat_unit or ''}".strip())
                if k.km is not None:
                    parts.append(f"Km={k.km} {k.km_unit or ''}".strip())
                if k.substrate:
                    parts.append(f"substrate={k.substrate}")
                lines.append(f"  - {', '.join(parts)}")
        lines.append("")

    if r.references:
        lines.append("## References")
        for ref in r.references[:50]:
            authors = ", ".join(ref.authors[:3]) + (" et al." if len(ref.authors) > 3 else "")
            year = f" {ref.year}" if ref.year else ""
            lines.append(f"- {authors}{year}. {ref.title or '(no title)'} {ref.journal or ''}. PMID {ref.pmid or '?'}")
        if len(r.references) > 50:
            lines.append(f"- … and {len(r.references) - 50} more")
        lines.append("")

    if r.alphafold:
        lines.append("## AlphaFold prediction")
        af = r.alphafold
        lines.append(
            f"- model: {af.entry_id or af.model_entity_id or '?'} "
            f"(v{af.version if af.version is not None else '?'}, {af.tool or '?'})"
        )
        if af.plddt_mean is not None:
            lines.append(f"- mean pLDDT: {af.plddt_mean}")
        if af.fraction_very_high is not None:
            lines.append(
                f"- pLDDT fractions: very high {af.fraction_very_high} | "
                f"confident {af.fraction_confident if af.fraction_confident is not None else '?'} | "
                f"low {af.fraction_low if af.fraction_low is not None else '?'} | "
                f"very low {af.fraction_very_low if af.fraction_very_low is not None else '?'}"
            )
        if af.pdb_url:
            lines.append(f"- model file: {af.pdb_url}")
        lines.append("")

    if r.pdb_entries:
        lines.append("## Experimental structures (PDB)")
        lines.append("| PDB | database | method | resolution | ligands |")
        lines.append("|---|---|---|---|---|")
        for e in r.pdb_entries[:20]:
            res = e.resolution if e.resolution is not None else "?"
            lines.append(
                f"| {e.pdb_id} | {e.database} | {e.experimental_method or '?'} | {res} "
                f"| {', '.join(e.ligands) or '—'} |"
            )
        if len(r.pdb_entries) > 20:
            lines.append(f"\n… and {len(r.pdb_entries) - 20} more")
        lines.append("")

    if r.orthologs:
        lines.append("## Orthologs (OMA)")
        for o in r.orthologs[:15]:
            hog = f" [HOG {o.hog_id}]" if o.hog_id else ""
            lines.append(
                f"- {o.species or '?'} (taxon {o.taxon_id or '?'}) — "
                f"{o.omaid or o.canonical_id or '?'}{hog}"
            )
        if len(r.orthologs) > 15:
            lines.append(f"- … and {len(r.orthologs) - 15} more")
        lines.append("")

    if r.disorder:
        lines.append("## Disordered regions (MobiDB)")
        lines.append(", ".join(f"{d.start}-{d.end}" for d in r.disorder[:30]))
        if len(r.disorder) > 30:
            lines.append(f"… and {len(r.disorder) - 30} more")
        lines.append("")

    if r.drug_targets:
        lines.append("## Drug targets (ChEMBL)")
        for t in r.drug_targets:
            lines.append(
                f"- {t.name or t.chembl_id} ({t.target_type or '?'}, {t.organism or '?'})"
            )
            for m in t.mechanisms[:5]:
                phase = f", max phase {m.max_phase}" if m.max_phase is not None else ""
                lines.append(
                    f"  - {m.molecule_chembl_id or '?'}: "
                    f"{m.mechanism_of_action or m.action_type or 'mechanism'}{phase}"
                )
        lines.append("")

    lines.append("## Provenance")
    lines.append("| source | status | duration (s) | error |")
    lines.append("|---|---|---|---|")
    for p in r.provenance:
        lines.append(f"| {p.source} | {p.status} | {p.duration if p.duration is not None else '?'} | {p.error or ''} |")
    lines.append("")

    path = out_dir / f"{_slug(record)}.md"
    path.write_text("\n".join(lines))
    return path


def export_csv(record: ProteinRecord, out_dir: Path) -> Path:
    import csv

    path = out_dir / f"{_slug(record)}.csv"
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["field", "subfield", "value"])
        r = record
        writer.writerow(["identity", "record_id", r.record_id])
        writer.writerow(["identity", "query", f"{r.query.type}:{r.query.value}"])
        writer.writerow(["identity", "protein_name", r.protein_name or ""])
        writer.writerow(["identity", "gene", r.gene.primary or ""])
        writer.writerow(["identity", "gene_synonyms", ";".join(r.gene.synonyms)])
        writer.writerow(["identity", "organism", r.organism.scientific_name or ""])
        writer.writerow(["identity", "taxon_id", r.organism.taxon_id or ""])
        writer.writerow(["identity", "uniprot", r.accessions.uniprot or ""])
        for k, v in r.accessions.other.items():
            writer.writerow(["identity", f"acc_{k}", v])
        writer.writerow(["sequence", "length", r.sequence.length])
        writer.writerow(["sequence", "md5", r.sequence.md5])
        writer.writerow(["sequence", "source_tier", r.sequence.source_tier or ""])
        if r.analysis.sequence_stats:
            writer.writerow(["sequence", "molecular_weight", r.analysis.sequence_stats.molecular_weight])
            writer.writerow(["sequence", "pi", r.analysis.sequence_stats.pi])
        writer.writerow(["dna", "length", r.dna.length])
        writer.writerow(["dna", "gc", r.dna.gc if r.dna.gc is not None else ""])
        writer.writerow(["localization", "standard", r.localization.standard or ""])
        writer.writerow(["localization", "predicted", r.localization.predicted or ""])
        writer.writerow(["flags", "loc", r.flags.get("loc") or ""])
        for f in r.function:
            writer.writerow(["function", f.category or "", f.term or f.description or f.go_id or ""])
        for s in r.subcellular_location:
            writer.writerow(["subcellular_location", "", s.location])
        for d in r.domains:
            writer.writerow(["domain", d.id, f"{d.name}|{d.start or ''}-{d.end or ''}|{d.database}|{d.evalue if d.evalue is not None else ''}"])
        for p in r.ptms:
            writer.writerow(["ptm", p.type, f"{p.position or ''}|{p.description or ''}|{','.join(p.pmids)}|{','.join(p.evidence)}"])
        for t in r.topology:
            writer.writerow(["topology", t.kind, f"{t.start or ''}-{t.end or ''}|{t.side or ''}|{t.description or ''}"])
        for v in r.variants:
            writer.writerow(["variant", v.position or "", v.description or ""])
        for d in r.disease:
            writer.writerow(["disease", d.id or "", d.name or ""])
        for i in r.interactions:
            writer.writerow(["interaction", i.partner, f"{i.partner_name or ''}|{i.score if i.score is not None else ''}|{i.source}"])
        writer.writerow(["enzyme", "ec", r.enzyme.ec or ""])
        writer.writerow(["enzyme", "kegg_reaction", r.enzyme.kegg_reaction or ""])
        for k in r.enzyme.kinetics:
            writer.writerow(["kinetics", "", f"kcat={k.kcat}|km={k.km}|ph={k.ph}|substrate={k.substrate or ''}"])
        for p in r.pathways:
            writer.writerow(["pathway", p.id, p.name or ""])
        for ref in r.references:
            writer.writerow(["reference", ref.pmid or "", f"{ref.title or ''}|{ref.journal or ''}|{ref.year or ''}"])
        if r.alphafold:
            af = r.alphafold
            writer.writerow(["alphafold", af.entry_id or "",
                             f"v{af.version if af.version is not None else ''}|"
                             f"plddt={af.plddt_mean if af.plddt_mean is not None else ''}|"
                             f"{af.pdb_url or ''}"])
        for e in r.pdb_entries:
            writer.writerow(["pdb_entry", e.pdb_id,
                             f"{e.database}|{e.experimental_method or ''}|"
                             f"{e.resolution if e.resolution is not None else ''}|"
                             f"{';'.join(e.ligands)}"])
        for o in r.orthologs:
            writer.writerow(["ortholog", o.omaid or "",
                             f"{o.species or ''}|{o.taxon_id or ''}|{o.hog_id or ''}"])
        for d in r.disorder:
            writer.writerow(["disorder", f"{d.start}-{d.end}",
                             f"{d.evidence or ''}|{d.source or ''}"])
        for t in r.drug_targets:
            writer.writerow(["drug_target", t.chembl_id or "",
                             f"{t.name or ''}|{t.target_type or ''}|{t.organism or ''}|"
                             f"mechanisms={len(t.mechanisms)}"])
        for p in r.provenance:
            writer.writerow(["provenance", p.source, f"{p.status}|{p.error or ''}"])
    return path


def export_all(
    record: ProteinRecord,
    formats: tuple[str, ...],
    out_dir: Path,
) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    writers = {
        "json": export_json,
        "md": export_markdown,
        "fasta": export_fasta,
        "csv": export_csv,
    }
    paths: list[Path] = []
    for fmt in formats:
        fmt = fmt.lower().lstrip(".")
        if fmt not in writers:
            raise ValueError(f"unsupported export format {fmt!r}; use one of {SUPPORTED_FORMATS}")
        paths.append(writers[fmt](record, out_dir))
    return paths
