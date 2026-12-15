"""Completion markers for resumable stage outputs.

External tools (BOLTZ2, PPLM-Contact, HADDOCK3) may be killed mid-write,
leaving partial outputs that a naive existence check would happily reuse
(known incident: a 2.3 GB partial contact directory). The orchestrator
writes ``done.json`` into the stage's output directory ONLY after the
subprocess has succeeded and its outputs have been verified; resume reuses
the outputs only when the marker is present and every recorded file still
has its recorded size.

The marker is written atomically (tmp + os.replace), so it can never be
partially written itself.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

DONE_NAME = "done.json"


def write_done(out_dir: Path, files: list[Path]) -> None:
    """Atomically write ``done.json`` into ``out_dir`` recording the size of
    each file in ``files`` (stored relative to ``out_dir``).

    Call only after a stage has completed successfully.
    """
    info: dict = {
        "status": "ok",
        "completed_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "files": {},
    }
    for f in files:
        if not f.exists():
            continue
        try:
            rel = f.relative_to(out_dir).as_posix()
        except ValueError:
            rel = f.name
        info["files"][rel] = f.stat().st_size
    tmp = out_dir / (DONE_NAME + ".tmp")
    tmp.write_text(json.dumps(info, indent=2))
    os.replace(tmp, out_dir / DONE_NAME)


def is_complete(out_dir: Path) -> bool:
    """True when ``done.json`` exists in ``out_dir`` and every recorded file
    still exists with its recorded size (a partial or truncated output fails
    the check and forces a re-run)."""
    done = out_dir / DONE_NAME
    if not done.exists():
        return False
    try:
        info = json.loads(done.read_text())
    except (json.JSONDecodeError, OSError):
        return False
    if info.get("status") != "ok":
        return False
    files = info.get("files") or {}
    if not files:
        return False
    for rel, size in files.items():
        f = out_dir / rel
        if not f.is_file() or f.stat().st_size != size:
            return False
    return True
