"""Per-batch run locks (concurrent-run safety).

Nothing previously prevented two ``pifbif run`` processes from interleaving
on the same batch: they share work dirs, and the manifest is
last-writer-wins. ``RunLock`` takes an exclusive ``flock`` on
``cache/locks/<key>.lock`` for the duration of a batch run. The lock is tied
to the open file descriptor, so it is released automatically when the
process exits (crash or kill) — no stale lock files. The lock file records
the holder (pid/host) for diagnostics.
"""
from __future__ import annotations

import fcntl
import json
import os
import socket
import time
from pathlib import Path


class RunLockError(RuntimeError):
    """Raised when another process already holds the run lock."""


class RunLock:
    """Exclusive per-batch run lock (flock on a file under cache/locks/)."""

    def __init__(self, lock_path: Path):
        self.lock_path = lock_path
        self._fh = None

    def acquire(self, timeout: float = 0.0) -> None:
        """Acquire the lock exclusively.

        ``timeout`` 0 (default): fail fast with RunLockError if held.
        ``timeout`` > 0: wait up to that many seconds (0.5 s polling).
        """
        if self._fh is not None:
            raise RuntimeError("RunLock already held by this process")
        self.lock_path.parent.mkdir(parents=True, exist_ok=True)
        fh = open(self.lock_path, "a+")
        deadline = time.monotonic() + timeout
        while True:
            try:
                fcntl.flock(fh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                if time.monotonic() >= deadline:
                    holder = _read_holder(fh)
                    fh.close()
                    raise RunLockError(
                        f"batch run lock {self.lock_path.name} is held by "
                        f"{holder or 'another process'}"
                    ) from None
                time.sleep(0.5)
                continue
            except OSError as exc:
                fh.close()
                raise RunLockError(
                    f"could not acquire run lock {self.lock_path}: {exc}"
                ) from exc
            fh.seek(0)
            fh.truncate()
            fh.write(json.dumps({
                "pid": os.getpid(),
                "host": socket.gethostname(),
                "acquired_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            }))
            fh.flush()
            self._fh = fh
            return

    def release(self) -> None:
        if self._fh is None:
            return
        try:
            fcntl.flock(self._fh.fileno(), fcntl.LOCK_UN)
        finally:
            self._fh.close()
            self._fh = None

    def __enter__(self) -> RunLock:
        self.acquire()
        return self

    def __exit__(self, *exc) -> None:
        self.release()


def _read_holder(fh) -> str:
    """Best-effort holder description from the lock file (diagnostics)."""
    try:
        fh.seek(0)
        info = json.loads(fh.read() or "{}")
        return f"pid {info.get('pid')} on {info.get('host')}"
    except (json.JSONDecodeError, OSError, ValueError):
        return ""
