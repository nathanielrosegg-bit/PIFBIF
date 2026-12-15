"""Effector-scanner batch construction.

Reads a folder containing two FASTA files (``effectors.fasta`` and
``genome.fasta``), writes one protein record per sequence, and a batch
manifest that ``pifbif run Effector_scanner1 <batch_id>`` consumes.

Each record carries its role in ``flags["effector_scanner"]``:

    {"role": "effector" | "genome", "name": <FASTA header>,
     "source_file": "effectors.fasta" | "genome.fasta"}

The manifest stores ``input_dir`` so the orchestrator can direct its
outputs to ``<input_dir>/output/``.
"""

from __future__ import annotations

import json
import re
from datetime import UTC, datetime
from pathlib import Path

from pifbif.models import ProteinRecord, Query


def read_fasta_all(path: str | Path) -> list[tuple[str, str]]:
    """Parse a FASTA file into ``[(header, sequence), ...]`` (order preserved)."""
    out: list[tuple[str, str]] = []
    header: str | None = None
    parts: list[str] = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                out.append((header, "".join(parts)))
            header = line[1:]
            parts = []
        else:
            parts.append(line.upper())
    if header is not None:
        out.append((header, "".join(parts)))
    return out


def _safe_id(name: str) -> str:
    """Filesystem-safe id from a FASTA header's first token."""
    token = name.split()[0] if name.split() else ""
    return re.sub(r"[^A-Za-z0-9._-]+", "_", token).strip("_") or "protein"


def _save_record(config, rec: ProteinRecord) -> None:
    d = config.cache_dir / "records" / rec.record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())


def build_manifest(config, input_dir: str | Path) -> tuple[str, int, int]:
    """Read the two FASTA files, write records + a batch manifest.

    Returns ``(batch_id, n_effectors, n_genome)``.
    """
    input_dir = Path(input_dir).expanduser().resolve()
    eff_path = input_dir / "effectors.fasta"
    gen_path = input_dir / "genome.fasta"
    missing = [str(p) for p in (eff_path, gen_path) if not p.is_file()]
    if missing:
        raise FileNotFoundError(f"missing input file(s): {', '.join(missing)}")

    effs = read_fasta_all(eff_path)
    gens = read_fasta_all(gen_path)
    if not effs:
        raise ValueError(f"no sequences in {eff_path}")
    if not gens:
        raise ValueError(f"no sequences in {gen_path}")

    records: list[ProteinRecord] = []
    used: set[str] = set()

    def _add(header: str, seq: str, role: str, source_file: str) -> None:
        if not seq:
            return
        rid = f"{role[:3]}_{_safe_id(header)}"
        n = 2
        while rid in used:
            rid = f"{rid}_{n}"
            n += 1
        used.add(rid)
        rec = ProteinRecord(
            record_id=rid,
            query=Query(type="file", value=str(input_dir)),
        )
        rec.set_sequence(seq, "file")
        rec.protein_name = header
        rec.flags["effector_scanner"] = {
            "role": role,
            "name": header,
            "source_file": source_file,
        }
        _save_record(config, rec)
        records.append(rec)

    for header, seq in effs:
        _add(header, seq, "effector", "effectors.fasta")
    for header, seq in gens:
        _add(header, seq, "genome", "genome.fasta")

    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    batch_id = f"effscan_{stamp}"
    d = config.cache_dir / "records" / "batches"
    d.mkdir(parents=True, exist_ok=True)
    manifest = {
        "batch_id": batch_id,
        "query": str(input_dir),
        "query_type": "effector_scan",
        "organism": None,
        "created_at": datetime.now(UTC).isoformat(),
        "input_dir": str(input_dir),
        "n_effectors": len(effs),
        "n_genome": len(gens),
        "record_ids": [r.record_id for r in records],
    }
    (d / f"{batch_id}.json").write_text(json.dumps(manifest, indent=2))
    return batch_id, len(effs), len(gens)
