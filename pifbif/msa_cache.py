"""Per-protein MSA (a3m) cache shared across pairs and runs.

The contact stage's HHblits search is the pipeline's bottleneck: every pair
runs two searches against the 213 GB UniRef30 database, but the 6,964
benchmark pairs are built from only 368 unique proteins. This cache stores
each protein's HHblits a3m output once, keyed by the md5 of the exact
sequence HHblits searches (extracted from the monomer PDB the same way
PPLM-Contact does) plus the UniRef30 release name.

PPLM-Contact already skips HHblits when the target's ``.a3m`` file exists
in its workspace (run_pplm-contact.py step 1), so the orchestrator stages
cached MSAs into the workspace before invoking PPLM and stores fresh MSAs
back here afterwards.

Entries live under ``cache/msa/<key>/`` (shared Lustre — visible to every
worker) as ``msa.a3m`` plus a ``done.json`` completion marker (reuse.py),
so a partial copy can never be mistaken for a complete MSA.
"""
from __future__ import annotations

import hashlib
import os
import shutil
from pathlib import Path

from pifbif import reuse

# PPLM's PDB residue-name normalization (the sed in run_pplm-contact.py
# step 0) and its 3->1 letter map (pplm_contact/utils.py).
_RES_NORMALIZE = {
    "MEX": "CYS", "HID": "HIS", "HIE": "HIS", "HIP": "HIS",
    "MSE": "MET", "ASX": "ASN", "GLX": "GLN", "TYS": "TRP",
}
_RESTYPE_3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# Default UniRef30 prefix used when no `uniref30` setting / $PIFBIF_UNIREF30
# override is in effect (HHblits -d fallback for the MSA precompute pass).
DEFAULT_UNIREF30_PREFIX = str(
    Path.home() / "databases" / "uniclust30" / "UniRef30_2023_02"
)


def pdb_sequence(pdb_path: Path) -> str:
    """One-letter sequence of ``pdb_path`` (ALL chains, no chain filter).

    Replicates PPLM-Contact's extraction exactly (residue-name
    normalization + per-residue 3->1 mapping over ATOM lines), so the
    result is the sequence HHblits actually searches. Note there is NO
    chain filter: every ATOM line is consumed, so a multi-chain PDB yields
    the concatenation of all its chains (in file order). The MSA cache key
    is therefore the whole-PDB sequence, matching what the contact stage
    searches.
    """
    seq: list[str] = []
    last_res_idx = -1
    last_res_name = ""
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            res_name = _RES_NORMALIZE.get(line[17:20].strip(), line[17:20].strip())
            res_idx = int(line[22:26].strip())
            if last_res_idx != -1 and res_idx != last_res_idx:
                seq.append(_RESTYPE_3TO1[last_res_name])
            last_res_idx = res_idx
            last_res_name = res_name
    if last_res_name:
        seq.append(_RESTYPE_3TO1[last_res_name])
    return "".join(seq)


def msa_key(sequence: str, db_prefix: str | list[str]) -> str:
    """Cache key: md5 of the searched sequence + the DB release name(s).

    ``db_prefix`` may be a single DB prefix (str) or a list of DB prefixes
    (multi-DB HHblits). The key uses the sorted basename(s) of the DB
    prefix(es), so the same protein searched against the same *set* of
    databases shares one cache entry regardless of machine or prefix path.

    The single-DB key format is UNCHANGED (md5 of ``seq|release``), so
    existing single-DB cache entries stay valid.
    """
    if isinstance(db_prefix, str):
        releases = [Path(db_prefix).name]
    else:
        releases = sorted(Path(p).name for p in db_prefix)
    return hashlib.md5(f"{sequence}|{'|'.join(releases)}".encode()).hexdigest()


def enabled(settings: dict) -> bool:
    """Whether the MSA cache is enabled (setting ``msa_cache``, default on)."""
    return str(settings.get("msa_cache", "true")).strip().lower() not in (
        "0", "false", "no", "off",
    )


def entry_dir(cache_root: Path, key: str) -> Path:
    return Path(cache_root) / "msa" / key


def cached_msa(cache_root: Path, key: str) -> Path | None:
    """Path of a complete cached a3m for ``key``, or None."""
    entry = entry_dir(cache_root, key)
    msa = entry / "msa.a3m"
    if not msa.is_file() or msa.stat().st_size == 0:
        return None
    if not reuse.is_complete(entry):
        return None
    return msa


def store_msa(cache_root: Path, key: str, msa_src: Path) -> Path:
    """Atomically store a fresh a3m under ``key``; return the cached path.

    Concurrent stores of the same key are safe: identical content is
    written to a unique temp file and ``os.replace``d into place, and the
    completion marker is written only after the copy.
    """
    entry = entry_dir(cache_root, key)
    entry.mkdir(parents=True, exist_ok=True)
    msa = entry / "msa.a3m"
    tmp = entry / f"msa.a3m.part.{os.getpid()}"
    if tmp.exists():
        tmp.unlink()
    shutil.copyfile(msa_src, tmp)
    os.replace(tmp, msa)
    reuse.write_done(entry, [msa])
    return msa
