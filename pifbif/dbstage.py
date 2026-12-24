"""HHblits database staging for fast local (e.g. /dev/shm) access.

HHblits reads a database through a *prefix* path: it appends
``_hhm.ffdata``/``_hhm.ffindex`` (and prefers ``_a3m.*`` when present — see
hh-suite ``HHblitsDatabase``) to the prefix. Staging a database's files next
to a local prefix makes the search read from RAM instead of contended
Lustre. A database is identified by its *basename* (e.g.
``UniRef30_2023_02``); its six files are
``<basename>_{a3m,cs219,hhm}.{ffdata,ffindex}``.

``pifbif db-stage`` copies the required files idempotently and writes a
per-database ``.db_stage.<basename>.json`` completion marker (only after a
full, verified copy). Multiple databases can be staged into the same
destination directory (their file names are distinct by basename), which is
what the multi-DB HHblits search (``hhblits -d db1 -d db2 ...``) needs.
"""
from __future__ import annotations

import json
import os
import shutil
import time
from pathlib import Path

# The default (reference) database basename and the default source/destination
# locations (override: `pifbif db-stage --source/--dest` or .pifbif.yaml).
DB_BASENAME = "UniRef30_2023_02"
DEFAULT_SOURCE = Path.home() / "databases" / "uniclust30"
DEFAULT_DEST = Path("/dev/shm/uniref30")


def db_files(basename: str) -> tuple[str, ...]:
    """The six HHblits DB files for a database ``basename``.

    a3m (preferred when present), hhm (fallback), and cs219 (required by the
    iterative search — hhblits ``-n 3`` reads ``<prefix>_cs219.ffdata``).
    """
    return (
        f"{basename}_a3m.ffdata",
        f"{basename}_a3m.ffindex",
        f"{basename}_cs219.ffdata",
        f"{basename}_cs219.ffindex",
        f"{basename}_hhm.ffdata",
        f"{basename}_hhm.ffindex",
    )


# Backward-compat: the default database's files.
DB_FILES = db_files(DB_BASENAME)


def marker_name(basename: str) -> str:
    """The per-database completion marker file name."""
    return f".db_stage.{basename}.json"


def stage_db(source: Path, dest: Path, basename: str = DB_BASENAME,
             files: tuple[str, ...] | None = None,
             progress=None) -> dict:
    """Idempotently stage one database (by ``basename``) from ``source`` to
    ``dest``.

    ``files`` defaults to ``db_files(basename)``. A file is re-copied only
    when missing or its size differs from the source. The per-database
    ``.db_stage.<basename>.json`` marker is written atomically and only after
    every file has been verified. Returns the marker info dict.
    """
    if files is None:
        files = db_files(basename)
    source = Path(source)
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)

    sizes: dict[str, int] = {}
    for name in files:
        src = source / name
        if not src.is_file():
            raise FileNotFoundError(f"source DB file missing: {src}")
        sizes[name] = src.stat().st_size

    for name in files:
        dst = dest / name
        want = sizes[name]
        if dst.is_file() and dst.stat().st_size == want:
            continue
        tmp = dest / (name + ".part")
        if tmp.exists():
            tmp.unlink()
        shutil.copyfile(source / name, tmp)
        os.replace(tmp, dst)
        if progress is not None:
            progress(name, want)

    for name in files:
        dst = dest / name
        if not dst.is_file() or dst.stat().st_size != sizes[name]:
            raise RuntimeError(f"DB staging verification failed for {dst}")

    info = {
        "status": "ok",
        "source": str(source),
        "basename": basename,
        "staged_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "files": sizes,
    }
    marker = dest / marker_name(basename)
    tmp = dest / (marker_name(basename) + ".tmp")
    tmp.write_text(json.dumps(info, indent=2))
    os.replace(tmp, marker)
    return info


def stage_dbs(source: Path, dest: Path, basenames: list[str],
              progress=None) -> dict:
    """Stage multiple databases (a list of basenames) into ``dest``.

    Each database is staged independently with its own completion marker.
    Returns ``{basename: info}``.
    """
    results: dict[str, dict] = {}
    for b in basenames:
        results[b] = stage_db(source, dest, b, progress=progress)
    return results


def is_staged(dest: Path, basename: str = DB_BASENAME,
              files: tuple[str, ...] | None = None) -> bool:
    """True when the per-database marker exists and every recorded file still
    matches its recorded size (a partial or truncated file fails the check)."""
    if files is None:
        files = db_files(basename)
    dest = Path(dest)
    marker = dest / marker_name(basename)
    if not marker.is_file():
        return False
    try:
        info = json.loads(marker.read_text())
    except (json.JSONDecodeError, OSError):
        return False
    if info.get("status") != "ok":
        return False
    rec = info.get("files") or {}
    if set(rec) != set(files):
        return False
    for name in files:
        f = dest / name
        if not f.is_file() or f.stat().st_size != rec[name]:
            return False
    return True


def uniref30_prefix(dest: Path, basename: str = DB_BASENAME) -> str:
    """The HHblits DB prefix (``PIFBIF_UNIREF30`` value) for a staged
    database directory."""
    return str(Path(dest) / basename)
