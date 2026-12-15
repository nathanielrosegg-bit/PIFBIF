"""Benchmark dataset acquisition, selection, and manifest generation.

Downloads (if missing) two public datasets into ``cache/benchmark/datasets/``:

* **BM5-clean** (``haddocking/BM5-clean``) — 230+ protein-protein docking
  complexes with *unbound* partner structures, the *bound* reference, true-
  interface AIR restraints (``ambig.tbl``), and intermolecular contact lists
  (``ana_scripts/target.contacts5``). Ground truth for docking + contact.
* **DFVF** (``sysbio.unl.edu/DFVF``) — fungal virulence-factor lists; the
  ``plants`` (158) and ``Herb`` (475) categories are fungal plant-pathogen
  effectors with UniProt ids and full protein sequences.

It then selects a stratified 25-complex BM5 subset (evenly spaced across the
i-RMSD difficulty range) and up to 20 same-organism effector pairs, and writes
a PIFBIF *batch* manifest (``cache/records/batches/benchmark_<ts>.json``) whose
records carry the per-entry metadata in ``ProteinRecord.flags["benchmark"]``.
The benchmark pipeline (``pipeline_benchmark`` / ``benchmark_chain``) consumes
that manifest via ``pifbif run pipeline_benchmark <batch_id>``.
"""

from __future__ import annotations

import json
import logging
import math
import re
import shutil
import subprocess
from datetime import UTC, datetime
from pathlib import Path

from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, Query

log = logging.getLogger("pifbif.benchmark")

BM5_REPO = "https://github.com/haddocking/BM5-clean"
DFVF_URLS = {
    "plants": "http://sysbio.unl.edu/DFVF/Download/plants.txt",
    "Herb": "http://sysbio.unl.edu/DFVF/Download/Herb.txt",
}
# Standard 20 amino acids (BOLTZ2-safe sequences).
_STD_AA = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+")


# ---------------------------------------------------------------------------
# Dataset acquisition
# ---------------------------------------------------------------------------

def datasets_dir(config) -> Path:
    return config.cache_dir / "benchmark" / "datasets"


def ensure_bm5(config) -> Path:
    """Return the BM5 ``HADDOCK-ready`` dir, cloning the repo if missing."""
    ds = datasets_dir(config)
    bm5 = ds / "BM5-clean"
    haddock_ready = bm5 / "HADDOCK-ready"
    if (haddock_ready / "i-RMSD.dat").exists():
        return haddock_ready
    ds.mkdir(parents=True, exist_ok=True)
    if bm5.exists():
        shutil.rmtree(bm5)
    proc = subprocess.run(
        ["git", "clone", "--depth", "1", BM5_REPO, str(bm5)],
        capture_output=True, text=True,
    )
    if proc.returncode != 0 or not (haddock_ready / "i-RMSD.dat").exists():
        raise RuntimeError(
            f"BM5 clone failed (exit {proc.returncode}): "
            f"{(proc.stderr or proc.stdout or '')[-500:]}"
        )
    return haddock_ready


def ensure_dfvf(config) -> dict[str, Path]:
    """Return {category: path} for the DFVF plant-pathogen lists, downloading
    any that are missing (via the project's HttpClient: timeout + retries)."""
    ds = datasets_dir(config) / "DFVF"
    ds.mkdir(parents=True, exist_ok=True)
    out: dict[str, Path] = {}
    client = HttpClient(config)
    for name, url in DFVF_URLS.items():
        path = ds / f"{name}.txt"
        if not path.exists() or path.stat().st_size == 0:
            path.write_bytes(client.get(url))
        out[name] = path
    return out


# ---------------------------------------------------------------------------
# Selection
# ---------------------------------------------------------------------------

def _bm5_required(haddock_ready: Path, pdb: str) -> list[Path]:
    d = haddock_ready / pdb
    return [
        d / f"{pdb}_r_u.pdb",
        d / f"{pdb}_l_u.pdb",
        d / f"{pdb}_target.pdb",
        d / f"{pdb}_ambig.tbl",
        d / "ana_scripts" / "target.contacts5",
    ]


# Standard 20 amino acids (3-letter PDB codes) + selenomethionine. Water
# (HOH/WAT) is ignored. Any OTHER non-standard residue (cofactors such as
# GDP/ATP/NAD/FAD, modified residues such as HEC/CFE) makes a complex
# INELIGIBLE: HADDOCK3's ``prodigyprotein`` scorer rejects them ("Unsupported
# non-standard amino acid"), so 0 models score, no cluster forms, and
# ``clustfcc`` crashes on all-None scores.
_BM5_STD_RES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE",
}
_BM5_WATER = {"HOH", "WAT"}


def _bm5_nonstd_residues(haddock_ready: Path, pdb: str) -> set[str]:
    """Non-standard (non-water) residue codes present in the unbound monomers."""
    found: set[str] = set()
    for side in ("r_u", "l_u"):
        f = haddock_ready / pdb / f"{pdb}_{side}.pdb"
        if not f.exists():
            continue
        with open(f) as fh:
            for line in fh:
                if line.startswith(("ATOM", "HETATM")):
                    res = line[17:20].strip()
                    if res and res not in _BM5_STD_RES and res not in _BM5_WATER:
                        found.add(res)
    return found


def select_bm5(haddock_ready: Path, n: int = 25) -> list[dict]:
    """Select ``n`` BM5 complexes, evenly spaced across the i-RMSD difficulty
    range (easy -> hard). Eligible complexes must have all required files AND
    clean unbound monomers (standard 20 AA + MSE + water only — no cofactors
    or modified residues, which HADDOCK3's prodigyprotein scorer rejects).
    """
    irmsd_file = haddock_ready / "i-RMSD.dat"
    entries: list[tuple[str, float]] = []
    dropped: list[tuple[str, str]] = []
    for line in irmsd_file.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        pdb = parts[0].split("/")[0]
        try:
            irmsd = float(parts[1])
        except ValueError:
            continue
        if not all(p.exists() for p in _bm5_required(haddock_ready, pdb)):
            dropped.append((pdb, "missing required files"))
            continue
        nonstd = _bm5_nonstd_residues(haddock_ready, pdb)
        if nonstd:
            dropped.append((pdb, f"non-standard residues {sorted(nonstd)}"))
            continue
        entries.append((pdb, irmsd))
    if dropped:
        log.info("select_bm5: dropped %d ineligible complex(es): %s",
                 len(dropped),
                 "; ".join(f"{pdb} ({reason})" for pdb, reason in dropped))
    entries.sort(key=lambda x: x[1])
    m = len(entries)
    if m == 0 or n <= 0:
        return []
    if m <= n:
        idxs = list(range(m))
    elif n == 1:
        idxs = [0]
    else:
        idxs = [round(i * (m - 1) / (n - 1)) for i in range(n)]
    seen: set[str] = set()
    result: list[dict] = []
    for i in idxs:
        pdb, irmsd = entries[i]
        if pdb in seen:
            continue
        seen.add(pdb)
        d = haddock_ready / pdb
        result.append({
            "pdb": pdb,
            "i_rmsd": irmsd,
            "receptor": str(d / f"{pdb}_r_u.pdb"),
            "ligand": str(d / f"{pdb}_l_u.pdb"),
            "reference": str(d / f"{pdb}_target.pdb"),
            "ambig": str(d / f"{pdb}_ambig.tbl"),
            "contacts5": str(d / "ana_scripts" / "target.contacts5"),
        })
        if len(result) >= n:
            break
    return result


# ---------------------------------------------------------------------------
# Structure scoring (BOLTZ2 monomer predictions vs ground-truth PDBs)
# ---------------------------------------------------------------------------

# 3-letter PDB residue codes -> one-letter (standard 20 + selenomethionine).
_THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}


def extract_seq_from_pdb(pdb: Path) -> str:
    """One-letter-code sequence of the protein residues in a PDB file.

    One letter per RESIDUE (atoms of the same residue are collapsed);
    standard 20 AA + MSE (mapped to M); water and other ligands are skipped.
    """
    seq: list[str] = []
    prev_key: tuple[str, str] | None = None
    with open(pdb) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                one = _THREE_TO_ONE.get(line[17:20].strip())
                if not one:
                    continue
                key = (line[21], line[22:26].strip())  # (chain, residue number)
                if key != prev_key:
                    seq.append(one)
                    prev_key = key
    return "".join(seq)


def ca_coordinates(pdb: Path) -> list[tuple[float, float, float]]:
    """C-alpha coordinates in residue order from a PDB file."""
    coords: list[tuple[float, float, float]] = []
    with open(pdb) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
                coords.append((float(line[30:38]), float(line[38:46]),
                              float(line[46:54])))
    return coords


def _jacobi_eigh3(A: list[list[float]]) -> tuple[list[float], list[list[float]]]:
    """Eigendecomposition of a symmetric 3x3 matrix (cyclic Jacobi rotations).

    Returns ``(w, V)``: eigenvalues and the matrix whose COLUMNS are the
    corresponding orthonormal eigenvectors (row-major lists).
    """
    A = [list(map(float, row)) for row in A]
    V = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(100):
        p, q = 0, 1
        for i, j in ((0, 1), (0, 2), (1, 2)):
            if abs(A[i][j]) > abs(A[p][q]):
                p, q = i, j
        apq = A[p][q]
        if abs(apq) < 1e-14:
            break
        theta = 0.5 * math.atan2(2.0 * apq, A[q][q] - A[p][p])
        c, s = math.cos(theta), math.sin(theta)
        # A <- G^T A G and V <- G^T V (G rotates the p/q plane)
        for k in range(3):
            akp, akq = A[k][p], A[k][q]
            A[k][p] = c * akp - s * akq
            A[k][q] = s * akp + c * akq
        for k in range(3):
            apk, aqk = A[p][k], A[q][k]
            A[p][k] = c * apk - s * aqk
            A[q][k] = s * apk + c * aqk
        for j in range(3):
            vjp, vjq = V[p][j], V[q][j]
            V[p][j] = c * vjp - s * vjq
            V[q][j] = s * vjp + c * vjq
    return [A[i][i] for i in range(3)], V


def _kabsch_rotate(pred: list[tuple[float, float, float]],
                   ref: list[tuple[float, float, float]]) -> list[tuple[float, float, float]]:
    """Optimal rigid superposition of ``pred`` onto ``ref`` (Kabsch).

    Returns the rotated+translated predicted coordinates (same length).
    Pure-python SVD of the 3x3 cross-covariance via its H^T H eigendecomposition.
    """
    n = len(pred)
    pc = [sum(p[i] for p in pred) / n for i in range(3)]
    rc = [sum(q[i] for q in ref) / n for i in range(3)]
    P = [[p[i] - pc[i] for i in range(3)] for p in pred]
    Q = [[q[i] - rc[i] for i in range(3)] for q in ref]
    # H = P^T Q
    H = [[sum(P[k][i] * Q[k][j] for k in range(n)) for j in range(3)]
         for i in range(3)]
    # SVD of H via the eigendecomposition of H^T H
    HtH = [[sum(H[k][i] * H[k][j] for k in range(3)) for j in range(3)]
           for i in range(3)]
    w, V = _jacobi_eigh3(HtH)
    order = sorted(range(3), key=lambda i: -w[i])
    w = [w[i] for i in order]
    V = [[V[k][i] for k in range(3)] for i in range(3)]
    s = [math.sqrt(max(wi, 0.0)) for wi in w]
    # left singular vectors U_j = H V_j / s_j, orthonormalized (Gram-Schmidt)
    U = [[0.0] * 3 for _ in range(3)]
    for j in range(3):
        if s[j] > 1e-12:
            for i in range(3):
                U[i][j] = sum(H[i][k] * V[k][j] for k in range(3)) / s[j]
        for k in range(j):
            dot = sum(U[i][j] * U[i][k] for i in range(3))
            for i in range(3):
                U[i][j] -= dot * U[i][k]
        nrm = math.sqrt(sum(U[i][j] * U[i][j] for i in range(3)))
        if nrm < 1e-12:
            # degenerate singular value: complete the basis arbitrarily
            for guess in ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)):
                v = list(guess)
                for k in range(j):
                    dot = sum(v[i] * U[i][k] for i in range(3))
                    for i in range(3):
                        v[i] -= dot * U[i][k]
                nrm = math.sqrt(sum(x * x for x in v))
                if nrm > 1e-12:
                    for i in range(3):
                        U[i][j] = v[i] / nrm
                    break
        else:
            for i in range(3):
                U[i][j] /= nrm
    # R = V D U^T with D = diag(1, 1, det(U V^T)) (proper rotation)
    M = [[sum(U[i][k] * V[j][k] for k in range(3)) for j in range(3)]
         for i in range(3)]
    detM = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    D = (1.0, 1.0, 1.0 if detM >= 0.0 else -1.0)
    R = [[sum(V[i][k] * D[k] * U[j][k] for k in range(3)) for j in range(3)]
         for i in range(3)]
    # P_rot = P @ R^T (centered), shifted back onto the reference frame
    return [
        tuple(sum(P[i][k] * R[j][k] for k in range(3)) + rc[j] for j in range(3))
        for i in range(n)
    ]


def score_structure(pred_pdb: Path, ref_pdb: Path) -> dict:
    """Score a predicted structure against a ground-truth PDB.

    The predicted C-alpha trace is optimally superposed onto the reference
    (Kabsch) and paired by residue order (same sequence expected). Returns
    ``n_residues``, the global C-alpha ``ca_rmsd`` (A), and the normalized
    ``tm_score`` (0-1; 1.0 = identical, ~0.5 = correct fold).
    """
    pred = ca_coordinates(pred_pdb)
    ref = ca_coordinates(ref_pdb)
    n = min(len(pred), len(ref))
    if n < 3:
        return {"n_residues": n, "ca_rmsd": None, "tm_score": None}
    rotated = _kabsch_rotate(pred[:n], ref[:n])
    d = [math.sqrt(sum((rotated[i][j] - ref[i][j]) ** 2 for j in range(3)))
         for i in range(n)]
    rmsd = math.sqrt(sum(x * x for x in d) / n)
    c = 0.5 * (1.5 * (n - 2) + 1.0) ** (1.0 / 3.0)
    tm = (c / n) * sum(1.0 / math.sqrt(x * x + c * c) for x in d)
    return {"n_residues": n, "ca_rmsd": rmsd, "tm_score": tm}


def parse_dfvf(paths: dict[str, Path]) -> list[dict]:
    """Parse DFVF txt files into a list of effector dicts."""
    effs: list[dict] = []
    for name, path in paths.items():
        text = path.read_text()
        # lookahead split: keep the "UniProtID:" prefix inside each block
        for block in re.split(r"(?m)^(?=UniProtID:)", text):
            if not block.strip():
                continue

            def field(label: str, blk: str = block) -> str:
                m = re.search(rf"{re.escape(label)}:\s*(.+)", blk)
                return m.group(1).strip() if m else ""

            uniprot = field("UniProtID")
            gene = field("Gene Symbol")
            organism = field("Organism")
            taxon = field("Taxonomy ID")
            length_s = field("Protein Length")
            idx = block.find("Protein Sequence:")
            if idx == -1:
                continue
            seq = re.sub(r"[^A-Z]", "", block[idx + len("Protein Sequence:"):])
            if not uniprot or not seq:
                continue
            try:
                length = int(length_s)
            except ValueError:
                length = len(seq)
            effs.append({
                "uniprot": uniprot,
                "gene": gene,
                "organism": organism,
                "taxon": taxon,
                "length": length,
                "sequence": seq,
                "source": name,
            })
    return effs


def select_effector_pairs(
    effs: list[dict], n_pairs: int | None = 20, min_len: int = 50, max_len: int = 400,
    per_org_cap: int | None = 2,
) -> list[dict]:
    """Select same-organism effector pairs.

    Effectors are filtered to ``min_len <= length <= max_len`` with a
    BOLTZ2-safe sequence (standard 20 AA only). Pairs are formed within the
    same organism (the production use case: scanning a set of effectors from a
    pathogen); organisms are visited most-effectors-first. ``n_pairs`` caps the
    total number of pairs (None = no cap); ``per_org_cap`` caps pairs per
    organism (None = no cap). Defaults (20 total, 2 per organism) keep the set
    diverse; pass ``n_pairs=None, per_org_cap=None`` for the full database.
    """
    valid = [
        e for e in effs
        if min_len <= e["length"] <= max_len and _STD_AA.fullmatch(e["sequence"])
    ]
    by_org: dict[str, list[dict]] = {}
    for e in valid:
        by_org.setdefault(e["organism"] or "unknown", []).append(e)
    candidates = [(org, es) for org, es in by_org.items() if len(es) >= 2]
    candidates.sort(key=lambda x: (-len(x[1]), x[0]))
    pairs: list[dict] = []
    for org, es in candidates:
        if n_pairs is not None and len(pairs) >= n_pairs:
            break
        es = sorted(es, key=lambda e: (e["length"], e["uniprot"]))
        taken = 0
        for i in range(len(es)):
            for j in range(i + 1, len(es)):
                if (per_org_cap is not None and taken >= per_org_cap) \
                        or (n_pairs is not None and len(pairs) >= n_pairs):
                    break
                a, b = es[i], es[j]
                pairs.append({
                    "organism": org,
                    "a": {"name": a["gene"] or a["uniprot"], "uniprot": a["uniprot"],
                          "organism": a["organism"], "sequence": a["sequence"],
                          "length": a["length"]},
                    "b": {"name": b["gene"] or b["uniprot"], "uniprot": b["uniprot"],
                          "organism": b["organism"], "sequence": b["sequence"],
                          "length": b["length"]},
                })
                taken += 1
            if (per_org_cap is not None and taken >= per_org_cap) \
                    or (n_pairs is not None and len(pairs) >= n_pairs):
                break
    return pairs


# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------

def _save_record(config, rec: ProteinRecord) -> None:
    d = config.cache_dir / "records" / rec.record_id
    d.mkdir(parents=True, exist_ok=True)
    (d / "record.json").write_text(rec.to_json())


def build_manifest(
    config, n_bm5: int = 25, n_effector_pairs: int | None = 20,
    min_len: int = 50, max_len: int = 400, per_org_cap: int | None = 2,
) -> str:
    """Acquire datasets, select entries, write records + batch manifest.

    ``n_bm5=0`` skips the BM5 track; ``n_effector_pairs=None`` with
    ``per_org_cap=None`` selects ALL same-organism effector pairs (the full
    effector database). Returns the new ``batch_id``.
    """
    haddock_ready = ensure_bm5(config) if n_bm5 else None
    dfvf = ensure_dfvf(config)
    bm5_entries = select_bm5(haddock_ready, n_bm5) if n_bm5 else []
    effs = parse_dfvf(dfvf)
    effector_pairs = select_effector_pairs(
        effs, n_effector_pairs, min_len, max_len, per_org_cap)

    records: list[ProteinRecord] = []
    for e in bm5_entries:
        rid = f"bm5_{e['pdb']}"
        rec = ProteinRecord(record_id=rid, query=Query(type="gene", value=rid))
        rec.flags["benchmark"] = {"track": "bm5", **e}
        records.append(rec)
    for i, p in enumerate(effector_pairs, start=1):
        rid = f"eff_{i:03d}"
        rec = ProteinRecord(record_id=rid, query=Query(type="gene", value=rid))
        rec.flags["benchmark"] = {"track": "effector", **p}
        records.append(rec)

    for rec in records:
        _save_record(config, rec)

    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    batch_id = f"benchmark_{stamp}"
    d = config.cache_dir / "records" / "batches"
    d.mkdir(parents=True, exist_ok=True)
    manifest = {
        "batch_id": batch_id,
        "query": "benchmark",
        "query_type": "benchmark",
        "organism": None,
        "created_at": datetime.now(UTC).isoformat(),
        "n_bm5": len(bm5_entries),
        "n_effector_pairs": len(effector_pairs),
        "record_ids": [r.record_id for r in records],
    }
    (d / f"{batch_id}.json").write_text(json.dumps(manifest, indent=2))
    return batch_id


# ---------------------------------------------------------------------------
# Effector validation set (known effector-host complexes)
# ---------------------------------------------------------------------------
#
# A small curated set of crystal structures of *Magnaporthe oryzae* (rice
# blast) effectors bound to their rice host targets (HMA/S-domain immune
# receptors). Used to validate the docking pipeline on known complexes
# (track ``effector_validation``). The receptor/ligand PDBs are the BOUND
# chains extracted from the complex (no unbound structures are available),
# so monomer prediction and docking start from the bound conformations.

VALIDATION_DATA = (
    Path(__file__).resolve().parent.parent / "data" / "effector_validation.json"
)
RCSB_PDB_URL = "https://files.rcsb.org/download/{pdb}.pdb"

# Ions / ligands to skip when extracting protein chains (not residues).
# The ligand codes below (ADP, ACO, BLD, EDO, EPE, FRU, IHP, MLA, NAG,
# U5P) are small molecules / glycans present in the validation complexes
# (e.g. EDO+SO4 in 5A6W, NAG glycans in 4MN8/4LSX/2XQR, IP6+acetyl-CoA in
# 5W3X, brassinolide in 4LSX, ADP/UDP in 7CRC/6J5T). Each was verified to
# have no alpha-carbon (CA) atom, i.e. they are NOT modified amino acids,
# so they are dropped rather than remapped.
_VALIDATION_SKIP = {
    "CL", "NA", "K", "MG", "CA", "FE", "MN", "ZN", "CD", "SO4", "PO4",
    "BR", "I", "SE", "NI", "CO", "CU",
    "ADP", "ACO", "BLD", "EDO", "EPE", "FRU", "IHP", "MLA", "NAG", "U5P",
}


def load_validation_set() -> list[dict]:
    """Load the curated effector-host validation complexes."""
    data = json.loads(VALIDATION_DATA.read_text())
    return data["complexes"]


def _fetch_pdb(config, pdb_id: str, dest_dir: Path) -> Path:
    """Download a PDB from RCSB into ``dest_dir`` (project HttpClient)."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    path = dest_dir / f"{pdb_id}.pdb"
    if not path.exists() or path.stat().st_size == 0:
        client = HttpClient(config)
        path.write_bytes(client.get(RCSB_PDB_URL.format(pdb=pdb_id)))
    return path


def _extract_chain(pdb_path: Path, chain: str, dest: Path,
                   new_chain: str) -> Path:
    """Extract one chain from a PDB, renumbering it to ``new_chain``.

    Keeps ATOM lines and HETATM lines for standard amino acids (+ MSE).
    Skips water, ions, and bound ligands / glycans (see ``_VALIDATION_SKIP``).
    Raises on any other non-standard residue (e.g. a modified amino acid).
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(pdb_path) as fh, open(dest, "w") as out:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            res = line[17:20].strip()
            ch = line[21]
            if ch != chain:
                continue
            if res in _BM5_WATER or res in _VALIDATION_SKIP:
                continue
            if res not in _BM5_STD_RES:
                raise RuntimeError(
                    f"non-standard residue {res} in {pdb_path.name} "
                    f"chain {chain}")
            out.write(line[:21] + new_chain + line[22:])
            n += 1
    if n == 0:
        raise RuntimeError(
            f"no atoms found for chain {chain} in {pdb_path.name}")
    return dest


def _chain_atoms(pdb_path: Path, chain: str) -> list[tuple]:
    """Return ``[(resnum, res, atom, x, y, z)]`` for one chain (protein only)."""
    out = []
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            res = line[17:20].strip()
            ch = line[21]
            if ch != chain:
                continue
            if res in _BM5_WATER or res in _VALIDATION_SKIP:
                continue
            if res not in _BM5_STD_RES:
                raise RuntimeError(
                    f"non-standard residue {res} in {pdb_path.name} "
                    f"chain {chain}")
            resnum = int(line[22:26])
            atom = line[12:16].strip()
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            out.append((resnum, res, atom, x, y, z))
    return out


def _interface_contacts(atoms_a: list[tuple], atoms_b: list[tuple],
                        cutoff: float = 5.0) -> list[tuple]:
    """Atom-level contacts ``<= cutoff`` between two atom lists.

    Returns ``[(resnum_A, atom_A, resnum_B, atom_B, dist), ...]``.
    """
    pairs = []
    for ra, _resa, aa, xa, ya, za in atoms_a:
        for rb, _resb, ab, xb, yb, zb in atoms_b:
            d2 = (xa - xb) ** 2 + (ya - yb) ** 2 + (za - zb) ** 2
            if d2 <= cutoff * cutoff:
                pairs.append((ra, aa, rb, ab, math.sqrt(d2)))
    return pairs


def _write_contacts5(contacts: list[tuple], path: Path) -> None:
    """Write ``contacts5`` rows: ``resnum_A A atomA resnum_B B atomB dist``."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for ra, aa, rb, ab, dist in contacts:
            fh.write(f"{ra} A {aa} {rb} B {ab} {dist:.6f}\n")


def _write_ambig(contacts: list[tuple], path: Path) -> None:
    """Write a HADDOCK AIR ``ambig.tbl`` with one assign per 1st-partner
    (receptor / chain A) interface residue, matching the BM5 format."""
    by_host: dict[int, set[int]] = {}
    for ra, _aa, rb, _ab, _dist in contacts:
        by_host.setdefault(ra, set()).add(rb)
    path.parent.mkdir(parents=True, exist_ok=True)
    hosts = sorted(by_host)
    with open(path, "w") as fh:
        fh.write("\n! HADDOCK AIR restraints for 1st partner\n!\n")
        for i, host_res in enumerate(hosts):
            eff_res = sorted(by_host[host_res])
            fh.write(f"assign ( resid {host_res}  and segid A)\n")
            fh.write("       (\n")
            for j, er in enumerate(eff_res):
                if j > 0:
                    fh.write("     or\n")
                fh.write(f"        ( resid {er}  and segid B)\n")
            fh.write("       )  2.0 2.0 0.0\n")
            if i < len(hosts) - 1:
                fh.write("!\n")


def build_validation_manifest(config) -> str:
    """Build the effector-host validation batch.

    For each curated complex: fetch the PDB from RCSB, extract the host
    (receptor -> chain A) and effector (ligand -> chain B) chains, compute
    the atom-level interface (``contacts5`` + ``ambig.tbl``), and write a
    record with track ``effector_validation``. Returns the new ``batch_id``.
    """
    complexes = load_validation_set()
    ds = datasets_dir(config) / "validation"
    ds.mkdir(parents=True, exist_ok=True)

    records: list[ProteinRecord] = []
    for c in complexes:
        pdb = c["pdb"]
        pdb_dir = ds / pdb
        pdb_path = _fetch_pdb(config, pdb, pdb_dir)

        host_pdb = _extract_chain(pdb_path, c["host_chain"],
                                  pdb_dir / f"{pdb}_host.pdb", "A")
        eff_pdb = _extract_chain(pdb_path, c["effector_chain"],
                                 pdb_dir / f"{pdb}_effector.pdb", "B")

        # Reference = both chains of the bound complex.
        ref_pdb = pdb_dir / f"{pdb}_reference.pdb"
        ref_pdb.write_text(host_pdb.read_text() + eff_pdb.read_text())

        host_atoms = _chain_atoms(host_pdb, "A")
        eff_atoms = _chain_atoms(eff_pdb, "B")
        contacts = _interface_contacts(host_atoms, eff_atoms, 5.0)
        if not contacts:
            raise RuntimeError(f"no interface contacts found for {pdb}")

        contacts5 = pdb_dir / "ana_scripts" / "target.contacts5"
        _write_contacts5(contacts, contacts5)
        ambig = pdb_dir / f"{pdb}_ambig.tbl"
        _write_ambig(contacts, ambig)

        rid = f"val_{pdb}"
        rec = ProteinRecord(record_id=rid, query=Query(type="gene", value=rid))
        rec.flags["benchmark"] = {
            "track": "effector_validation",
            "pdb": pdb,
            "receptor": str(host_pdb),
            "ligand": str(eff_pdb),
            "reference": str(ref_pdb),
            "ambig": str(ambig),
            "contacts5": str(contacts5),
            "effector": c["effector"],
            "host": c["host"],
            "host_domain": c.get("host_domain"),
            "pathogen": c["pathogen"],
            "host_organism": c["host_organism"],
            "reference_citation": c["reference"],
        }
        records.append(rec)

    for rec in records:
        _save_record(config, rec)

    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    batch_id = f"validation_{stamp}"
    d = config.cache_dir / "records" / "batches"
    d.mkdir(parents=True, exist_ok=True)
    manifest = {
        "batch_id": batch_id,
        "query": "effector_validation",
        "query_type": "effector_validation",
        "organism": None,
        "created_at": datetime.now(UTC).isoformat(),
        "n_validation": len(records),
        "record_ids": [r.record_id for r in records],
    }
    (d / f"{batch_id}.json").write_text(json.dumps(manifest, indent=2))
    return batch_id
