"""Multi-server fleet layer: distribute adapter steps across workers.

The control node (the machine that invokes ``pifbif run``) subdivides work
across a configurable set of workers (a local worker plus remote workers
reached over SSH). The design goals:

* **Machine-specific but configurable.** The worker list, their capacities,
  and their per-worker UniRef30 ``db_cache`` live in the ``fleet:`` section of
  ``.pifbif.yaml``. A single local worker (``max_jobs=K``) reproduces
  entry-level parallelism on a desktop; adding a remote worker scales out.
* **The whole step runs on the worker.** ``pifbif worker-exec`` materializes,
  executes, and snapshots one adapter step on the machine it is invoked on,
  so the writer machine is the snapshot machine (avoids Lustre ``lazystatfs``
  stale-snapshot issues). The control node only orchestrates.
* **Atomic item claiming.** Per-run item state lives on shared Lustre with a
  global ``flock`` so two workers never run the same item. Stale claims
  (ssh drop / worker crash) are requeued by elapsed time.

Item kinds:

* ``msa``  — one HHblits search for one unique protein (protein-level, keyed
  by the MSA-cache key). Fills the MSA cache so BOLTZ2/contact start warm.
* ``stage`` — one adapter step (BOLTZ2 / PPLM-Contact / HADDOCK3) for one pair.

The control node never hardcodes a machine: the local worker is simply the
worker with ``ssh: null``; if none is declared, the fleet is disabled and the
orchestrators run serially as before.
"""
from __future__ import annotations

import dataclasses
import fcntl
import json
import logging
import os
import shlex
import socket
import subprocess
import sys
import threading
import time
from collections.abc import Callable
from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from pifbif.config import Config

log = logging.getLogger("pifbif.fleet")

# Default interpreter for ``worker-exec``: the pifbif env's python as resolved
# on the control node. The fleet model assumes the same PIFBIF checkout and
# conda envs on every node (shared filesystem), so this path exists on the
# workers too; override per worker with ``python:`` in the fleet: section.
DEFAULT_WORKER_PYTHON = sys.executable


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

@dataclass
class Worker:
    """One execution target. ``ssh=None`` means the local (invoking) machine."""
    name: str
    ssh: str | None = None
    cores: int = 8
    gpus: int = 0
    db_cache: str | list[str] | None = None  # staged DB prefix(es) on this worker (None = Lustre)
    max_jobs: int = 4
    envs: list[str] = field(default_factory=list)
    python: str | None = None  # interpreter for worker-exec (default: shared pifbif env)

    @classmethod
    def from_dict(cls, d: dict) -> Worker:
        db_cache = d.get("db_cache")
        if isinstance(db_cache, str):
            db_cache = [db_cache]
        elif isinstance(db_cache, list):
            db_cache = [str(p) for p in db_cache]
        return cls(
            name=str(d["name"]),
            ssh=d.get("ssh"),
            cores=int(d.get("cores", 8)),
            gpus=int(d.get("gpus", 0)),
            db_cache=db_cache,
            max_jobs=int(d.get("max_jobs", 4)),
            envs=[str(e) for e in d.get("envs", [])],
            python=d.get("python"),
        )

    @property
    def db_cache_list(self) -> list[str]:
        """The worker's staged DB prefix(es) as a list (empty if None)."""
        if self.db_cache is None:
            return []
        if isinstance(self.db_cache, str):
            return [self.db_cache]
        return list(self.db_cache)

    @property
    def is_local(self) -> bool:
        return self.ssh is None

    def worker_python(self) -> str:
        # Local worker: use the invoking interpreter. Remote: the control
        # node's pifbif env python (shared filesystem), overridable per
        # worker with ``python:``.
        return self.python or (
            sys.executable if worker_is_local(self) else DEFAULT_WORKER_PYTHON
        )


@dataclass
class FleetConfig:
    workers: list[Worker] = field(default_factory=list)
    msa_cache_dir: str | None = None
    scheduler: str = "capacity"  # "capacity" | "round_robin"
    max_retries: int = 2  # bounded per-item retry count (0 = no retry)
    # Scale knobs (configurable via the fleet: section of .pifbif.yaml).
    gpu_headroom_weight: float = 10.0  # GPU headroom weight in Scheduler.assign
    poll_interval: float = 0.2  # seconds between dispatch polls in run_all
    stale_timeout: float = 3600.0  # seconds before a claimed item is requeued

    @classmethod
    def from_user_settings(cls, settings: dict) -> FleetConfig:
        fleet = settings.get("fleet") or {}
        if not isinstance(fleet, dict):
            fleet = {}
        workers = [Worker.from_dict(w) for w in fleet.get("workers", []) or []]
        return cls(
            workers=workers,
            msa_cache_dir=fleet.get("msa_cache_dir"),
            scheduler=str(fleet.get("scheduler", "capacity")),
            max_retries=int(fleet.get("max_retries", 2)),
            gpu_headroom_weight=float(fleet.get("gpu_headroom_weight", 10.0)),
            poll_interval=float(fleet.get("poll_interval", 0.2)),
            stale_timeout=float(fleet.get("stale_timeout", 3600.0)),
        )

    @property
    def enabled(self) -> bool:
        return len(self.workers) > 0

    def local_worker(self) -> Worker | None:
        for w in self.workers:
            if worker_is_local(w):
                return w
        return None

    def worker(self, name: str) -> Worker | None:
        for w in self.workers:
            if w.name == name:
                return w
        return None


# ---------------------------------------------------------------------------
# Items
# ---------------------------------------------------------------------------

@dataclass
class Item:
    """One unit of work dispatched to a worker."""
    item_id: str
    kind: str  # "msa" | "stage"
    cores: int = 1
    gpus: int = 0
    payload: dict = field(default_factory=dict)
    depends_on: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return dataclasses.asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> Item:
        return cls(
            item_id=d["item_id"],
            kind=d["kind"],
            cores=int(d.get("cores", 1)),
            gpus=int(d.get("gpus", 0)),
            payload=d.get("payload", {}),
            depends_on=list(d.get("depends_on", [])),
        )


# ---------------------------------------------------------------------------
# Per-run item state (shared Lustre, flock-based atomic claiming)
# ---------------------------------------------------------------------------

class ItemState:
    """Per-run item state under ``<run_dir>/items.json``.

    All read-modify-write mutations happen under a single global ``flock``
    (``<run_dir>/state.lock``) with an atomic write (tmp + ``os.replace``), so
    concurrent workers never corrupt the file and never claim the same item.
    """

    def __init__(self, run_dir: Path):
        self.run_dir = Path(run_dir)
        self.items_path = self.run_dir / "items.json"
        self.lock_path = self.run_dir / "state.lock"

    @contextmanager
    def _locked(self):
        self.run_dir.mkdir(parents=True, exist_ok=True)
        fh = open(self.lock_path, "a+")
        try:
            fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
            yield
        finally:
            fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
            fh.close()

    def _read(self) -> dict:
        if not self.items_path.exists():
            return {"items": {}}
        try:
            return json.loads(self.items_path.read_text() or "{}")
        except json.JSONDecodeError:
            return {"items": {}}

    def _write(self, data: dict) -> None:
        tmp = self.items_path.with_name(self.items_path.name + ".tmp")
        tmp.write_text(json.dumps(data, indent=2))
        os.replace(tmp, self.items_path)

    def init(self, items: list[Item]) -> None:
        """Register items (idempotent: existing entries are left untouched)."""
        with self._locked():
            data = self._read()
            for it in items:
                data["items"].setdefault(it.item_id, {
                    "item_id": it.item_id,
                    "kind": it.kind,
                    "status": "pending",
                    "worker": None,
                    "claimed_at": None,
                    "result": None,
                    "error": None,
                    "retries": 0,
                })
            self._write(data)

    def get(self, item_id: str) -> dict | None:
        return self._read()["items"].get(item_id)

    def claim(self, item_id: str, worker: str) -> bool:
        """Atomically claim a pending (or failed) item for ``worker``."""
        with self._locked():
            data = self._read()
            item = data["items"].get(item_id)
            if item is None or item["status"] not in ("pending", "failed"):
                return False
            item["status"] = "claimed"
            item["worker"] = worker
            item["claimed_at"] = time.time()
            self._write(data)
            return True

    def mark_done(self, item_id: str, result: dict) -> None:
        with self._locked():
            data = self._read()
            item = data["items"].get(item_id)
            if item is None:
                return
            item["status"] = "done"
            item["result"] = result
            item["error"] = None
            self._write(data)

    def mark_failed(self, item_id: str, error: str) -> None:
        with self._locked():
            data = self._read()
            item = data["items"].get(item_id)
            if item is None:
                return
            item["status"] = "failed"
            item["error"] = error
            self._write(data)

    def pending(self) -> list[str]:
        return [iid for iid, it in self._read()["items"].items()
                if it["status"] == "pending"]

    def all_settled(self) -> bool:
        items = self._read()["items"]
        return bool(items) and all(
            it["status"] in ("done", "failed") for it in items.values()
        )

    def requeue(self, item_id: str) -> None:
        """Reset an item to ``pending`` (e.g. a stale ``done`` whose
        artifacts are missing, so the run must happen again)."""
        with self._locked():
            data = self._read()
            item = data["items"].get(item_id)
            if item is None or item["status"] == "pending":
                return
            item["status"] = "pending"
            item["worker"] = None
            item["claimed_at"] = None
            item["result"] = None
            item["error"] = None
            self._write(data)

    def requeue_stale(self, timeout: float,
                      exclude: frozenset[str] = frozenset()) -> list[str]:
        """Requeue items claimed longer than ``timeout`` seconds (a worker
        crashed or the ssh dropped). ``exclude`` (item ids still being
        handled by a live dispatch thread) is never touched. Returns the
        requeued item ids."""
        now = time.time()
        requeued: list[str] = []
        with self._locked():
            data = self._read()
            for iid, it in data["items"].items():
                if iid in exclude:
                    continue
                claimed_at = it.get("claimed_at")
                if (it["status"] == "claimed" and claimed_at
                        and now - claimed_at > timeout):
                    it["status"] = "pending"
                    it["worker"] = None
                    it["claimed_at"] = None
                    requeued.append(iid)
            if requeued:
                self._write(data)
        return requeued

    def retry_count(self, item_id: str) -> int:
        """How many times ``item_id`` has already been retried."""
        item = self._read()["items"].get(item_id)
        return int(item.get("retries", 0)) if item else 0

    def requeue_with_retry(self, item_id: str) -> None:
        """Increment the retry count and reset a failed item to ``pending``
        (bounded per-item retry). The last error is kept for diagnostics."""
        with self._locked():
            data = self._read()
            item = data["items"].get(item_id)
            if item is None:
                return
            item["retries"] = int(item.get("retries", 0)) + 1
            item["status"] = "pending"
            item["worker"] = None
            item["claimed_at"] = None
            item["result"] = None
            self._write(data)


# ---------------------------------------------------------------------------
# Scheduler
# ---------------------------------------------------------------------------

class Scheduler:
    """Assign items to workers by remaining capacity (cores, GPUs, max_jobs)."""

    def __init__(self, fleet: FleetConfig):
        self.fleet = fleet
        self.gpu_weight = fleet.gpu_headroom_weight
        self._load: dict[str, dict] = {
            w.name: {"cores": 0, "gpus": 0, "jobs": 0} for w in fleet.workers
        }

    def _fits(self, w: Worker, item: Item) -> bool:
        load = self._load[w.name]
        if load["jobs"] >= w.max_jobs:
            return False
        if load["cores"] + item.cores > w.cores:
            return False
        if load["gpus"] + item.gpus > w.gpus:
            return False
        return True

    def assign(self, item: Item) -> Worker | None:
        """Pick the worker with the most remaining capacity that fits ``item``.

        GPU headroom is weighted ``gpu_headroom_weight``x core headroom (from
        the fleet config, default 10x) so GPU items land on the least-loaded
        GPU worker. Returns ``None`` if no worker can take it now.
        """
        best: Worker | None = None
        best_score: float | None = None
        for w in self.fleet.workers:
            if not self._fits(w, item):
                continue
            load = self._load[w.name]
            score = ((w.cores - load["cores"] - item.cores)
                     + self.gpu_weight * (w.gpus - load["gpus"] - item.gpus))
            if best_score is None or score > best_score:
                best_score = score
                best = w
        return best

    def commit(self, worker: Worker, item: Item) -> None:
        load = self._load[worker.name]
        load["cores"] += item.cores
        load["gpus"] += item.gpus
        load["jobs"] += 1

    def release(self, worker: Worker, item: Item) -> None:
        load = self._load[worker.name]
        load["cores"] = max(0, load["cores"] - item.cores)
        load["gpus"] = max(0, load["gpus"] - item.gpus)
        load["jobs"] = max(0, load["jobs"] - 1)


# ---------------------------------------------------------------------------
# Execution (worker-exec, local or over SSH)
# ---------------------------------------------------------------------------

def worker_is_local(worker: Worker, hostname: str | None = None) -> bool:
    """Whether ``worker`` is the invoking (local) machine.

    A worker is local when it is marked ``ssh: null`` OR its ``ssh`` target
    matches the current hostname — so a single shared ``.pifbif.yaml`` works
    no matter which node is the control node.
    """
    hostname = hostname or socket.gethostname()
    return worker.ssh is None or worker.ssh == hostname


def worker_exec_argv(worker: Worker, payload_path: Path) -> list[str]:
    """The argv that runs ``worker-exec`` on ``worker``'s machine."""
    py = worker.worker_python()
    return [py, "-m", "pifbif", "worker-exec", str(payload_path)]


def _exec_on_worker(worker: Worker, argv: list[str], env: dict | None = None,
                    timeout: float | None = None,
                    hostname: str | None = None) -> subprocess.CompletedProcess:
    """Run ``argv`` on ``worker`` (local subprocess, or over SSH).

    Module-level so tests can fake it. For remote workers the argv is joined
    into a single quoted shell command and run via ``ssh <target> <cmd>``.
    """
    base_env = os.environ.copy()
    if env:
        base_env.update(env)
    if worker_is_local(worker, hostname):
        return subprocess.run(argv, env=base_env, capture_output=True,
                              text=True, timeout=timeout)
    remote_cmd = " ".join(shlex.quote(a) for a in argv)
    return subprocess.run(["ssh", "-o", "BatchMode=yes", worker.ssh, remote_cmd],
                          env=base_env, capture_output=True, text=True, timeout=timeout)


def execute_item(item: Item, config: Config) -> dict:
    """Execute one item ON THIS machine (the worker-exec body).

    * ``stage`` items run a single adapter step (``adapter.run_step``), which
      writes ``io.json`` to the item's workdir.
    * ``msa`` items run one HHblits search (``msa_precompute.search_one``) and
      write ``io.json`` to the item's workdir.

    Returns the ``io.json`` payload.
    """
    payload = item.payload
    workdir = Path(payload.get("workdir", ""))
    if item.kind == "msa":
        from pifbif import msa_cache, msa_precompute
        cache_root = Path(payload["cache_root"])
        db_prefixes = payload.get("db_prefixes") or [payload["db_prefix"]]
        key = msa_cache.msa_key(payload["sequence"], db_prefixes)
        status = msa_precompute.search_one(
            cache_root, key, payload.get("label", "seq"),
            payload["sequence"], db_prefixes,
            payload.get("hhblits") or msa_precompute.default_hhblits(),
            int(payload.get("n_cpu", 8)),
            timeout=float(payload.get("timeout", 3600.0)),
        )
        ok = status in ("new", "cached")
        io = {
            "plugin": "hhblits",
            "record_id": payload.get("label", ""),
            "status": "ok" if ok else "error",
            "error": None if ok else status,
            "command": f"hhblits (msa search {key})",
            "duration": 0.0,
            "env_fingerprint": None,
            "inputs": {"key": key},
            "input_paths": {},
            "settings": {},
            "outputs": {},
        }
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps(io, indent=2))
        return io
    # stage item
    from pifbif import adapter
    from pifbif.adapter import _load_adapter_config_file, declared_settings, load_adapter_config
    from pifbif.models import ProteinRecord
    from pifbif.plugins import default_registry
    record = ProteinRecord.from_json(payload["record_json"])
    plugin = default_registry(config).get(payload["plugin"])
    if plugin is None:
        raise RuntimeError(f"plugin {payload['plugin']!r} not in registry")
    inputs = dict(payload.get("inputs") or {})
    # Inputs whose value is only known once an upstream item finished
    # (e.g. a BOLTZ2 model PDB): resolved here, on the worker, by glob.
    for name, spec in (payload.get("input_globs") or {}).items():
        matches = sorted(Path(spec["dir"]).glob(spec["glob"]))
        if not matches:
            raise RuntimeError(
                f"input {name!r}: no match for {spec['glob']!r} under {spec['dir']}")
        inputs[name] = str(matches[0])
    settings = dict(payload.get("settings") or {})
    user_settings = dict(payload.get("user_settings") or {})
    overrides = dict(payload.get("overrides") or {})
    extra_env = dict(payload.get("extra_env") or {})
    # Drop setting keys the plugin does not declare so benchmark-level keys
    # (e.g. ``use_fleet``) do not leak into the worker step and trigger
    # "unknown setting" warnings.
    cfg_path = payload.get("config_path")
    cfg = (_load_adapter_config_file(cfg_path) if cfg_path
           else load_adapter_config(plugin.plugin_dir))
    if cfg is not None:
        declared = declared_settings(cfg, plugin.plugin_dir)
        settings = {k: v for k, v in settings.items() if k in declared}
        user_settings = {k: v for k, v in user_settings.items() if k in declared}
        overrides = {k: v for k, v in overrides.items() if k in declared}
    # GPU policy, resolved on THIS machine (the worker's own GPUs):
    # "cpu" -> CUDA_VISIBLE_DEVICES="" (torch falls back to CPU); a numeric
    # index pins that device; "auto" picks the worker's freest GPU.
    gpu_setting = payload.get("gpu_setting")
    if gpu_setting is not None:
        gs = str(gpu_setting).strip().lower()
        if gs == "cpu":
            extra_env["CUDA_VISIBLE_DEVICES"] = ""
        elif gs.isdigit():
            extra_env["CUDA_VISIBLE_DEVICES"] = gs
            if "gpu_id" in settings:
                settings["gpu_id"] = gs
        else:  # "auto" (or anything unrecognized): pick locally
            idx = _pick_gpu_local()
            extra_env["CUDA_VISIBLE_DEVICES"] = str(idx)
            if "gpu_id" in settings:
                settings["gpu_id"] = str(idx)
    # Workers may not have conda on their default PATH; make it resolvable.
    _ensure_conda_on_path()
    io = adapter.run_step(
        plugin, record, config, workdir,
        inputs=inputs,
        settings=settings,
        user_settings=user_settings,
        overrides=overrides,
        extra_env=extra_env,
        config_path=Path(cfg_path) if cfg_path else None,
    )
    return io


def _pick_gpu_local() -> int:
    """Index of the GPU with the most free memory on THIS machine (0 if none)."""
    try:
        out = subprocess.run(
            ["nvidia-smi", "--query-gpu=index,memory.free",
             "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=30)
        if out.returncode == 0:
            best_idx, best_free = 0, -1
            for line in out.stdout.strip().splitlines():
                parts = [p.strip() for p in line.split(",")]
                if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
                    idx, free = int(parts[0]), int(parts[1])
                    if free > best_free:
                        best_idx, best_free = idx, free
            return best_idx
    except (subprocess.SubprocessError, OSError):
        pass
    return 0


def _ensure_conda_on_path() -> None:
    """Make ``conda`` resolvable on THIS machine (the worker).

    Some workers do not have conda on their default PATH, so ``conda run -n
    <env>`` from an adapter step would fail with ``[Errno 2] No such file or
    directory: 'conda'``. Derive the conda root from the worker's own
    interpreter (the pifbif conda env) and prepend its ``bin`` dir to PATH.
    No-op when the interpreter is not inside a conda root.
    """
    try:
        exe = Path(sys.executable).resolve()
        # <root>/envs/<env>/bin/python  ->  <root>
        conda_root = exe.parent.parent.parent.parent
        conda_bin = conda_root / "bin"
        if (conda_bin / "conda").is_file():
            cur = os.environ.get("PATH", "")
            parts = [p for p in cur.split(os.pathsep) if p]
            if str(conda_bin) not in parts:
                os.environ["PATH"] = os.pathsep.join([str(conda_bin)] + parts)
    except (OSError, ValueError):
        pass


def write_payload(run_dir: Path, item: Item) -> Path:
    """Write an item (full dict: id, kind, payload, deps) to the shared run
    dir; returns the path. ``worker-exec`` reads it back with
    ``Item.from_dict``."""
    payload_dir = Path(run_dir) / "payloads"
    payload_dir.mkdir(parents=True, exist_ok=True)
    path = payload_dir / f"{item.item_id}.json"
    path.write_text(json.dumps(item.to_dict(), indent=2))
    return path


def run_item(worker: Worker, item: Item, run_dir: Path, config: Config,
             timeout: float | None = None,
             exec_fn: Callable | None = None) -> dict:
    """Run one item on ``worker``; returns the ``io.json`` payload.

    The payload is written to the shared run dir, ``worker-exec`` is invoked
    on the worker (which runs the step and writes ``io.json`` to the item's
    workdir), and the resulting ``io.json`` is read back.
    """
    exec_fn = exec_fn or _exec_on_worker
    # Inject this worker's local staged DB(s) so the step reads the fast DB.
    # MSA items: replace any db_prefix whose basename matches a staged DB
    # with the local (fast) staged path; the rest stay on their original
    # (Lustre) paths. Stage items: PIFBIF_UNIREF30 gets the first staged
    # prefix (the main UniRef30).
    db_cache_list = worker.db_cache_list
    if db_cache_list:
        if item.kind == "msa":
            staged = {Path(p).name: p for p in db_cache_list}
            prefixes = item.payload.get("db_prefixes") or [
                item.payload.get("db_prefix")]
            item.payload["db_prefixes"] = [
                staged.get(Path(p).name, p) for p in prefixes]
            item.payload["db_prefix"] = item.payload["db_prefixes"][0]
        else:
            item.payload.setdefault("extra_env", {})[
                "PIFBIF_UNIREF30"] = db_cache_list[0]
    payload_path = write_payload(run_dir, item)
    workdir = Path(item.payload.get("workdir", ""))
    io_path = workdir / "io.json"

    def _read_io() -> dict | None:
        if io_path.exists():
            try:
                return json.loads(io_path.read_text())
            except json.JSONDecodeError:
                return None
        return None

    try:
        proc = exec_fn(worker, worker_exec_argv(worker, payload_path),
                       timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"status": "error", "error": f"worker-exec timed out after {timeout}s",
                "outputs": {}}
    if proc.returncode != 0:
        # Prefer the structured io.json error (written by run_step) over the
        # raw stderr tail, which may only show a warning and hide the cause.
        io = _read_io()
        if io is not None and io.get("status") != "ok":
            return io
        tail = (proc.stderr or proc.stdout or "")[-2000:]
        return {"status": "error",
                "error": f"worker-exec exit {proc.returncode}: {tail}",
                "outputs": {}}
    io = _read_io()
    if io is not None:
        return io
    return {"status": "error", "error": "worker-exec produced no io.json",
            "outputs": {}}


# ---------------------------------------------------------------------------
# Orchestration (run all items across the fleet)
# ---------------------------------------------------------------------------

def _safe_run_item(worker: Worker, item: Item, run_dir: Path, config: Config,
                   timeout: float | None, exec_fn: Callable) -> dict:
    """``run_item`` with unexpected exceptions converted to an error payload
    (one crashed item must not kill the whole run)."""
    try:
        return run_item(worker, item, run_dir, config, timeout=timeout,
                        exec_fn=exec_fn)
    except Exception as exc:
        return {"status": "error", "error": f"worker-exec crashed: {exc}",
                "outputs": {}}


def run_all(items: list[Item], fleet: FleetConfig, run_dir: Path, config: Config,
            state: ItemState | None = None, timeout: float | None = None,
            stale_timeout: float | None = None, max_retries: int | None = None,
            poll_interval: float | None = None,
            exec_fn: Callable | None = None) -> dict[str, dict]:
    """Run ``items`` across the fleet, respecting ``depends_on`` order.

    Items are dispatched **concurrently**: a thread pool runs ``run_item``
    for every ready item that fits a worker, and items that become ready
    (their dependencies settled) are picked up as soon as capacity frees.
    Items already ``done`` in ``state`` (a previous, crashed run) are seeded
    into the results and skipped, so a resumed run only re-runs what is
    missing. Returns ``{item_id: io_payload}``. A failed item is retried up
    to ``max_retries`` times (bounded per-item retry; defaults to
    ``fleet.max_retries``) before it is marked failed; the run completes
    when every item is settled.

    ``stale_timeout`` (seconds before a claimed item is requeued) and
    ``poll_interval`` (seconds between dispatch polls) default to the
    corresponding ``fleet`` config values when not given.
    """
    state = state or ItemState(run_dir)
    state.init(items)
    by_id = {it.item_id: it for it in items}
    scheduler = Scheduler(fleet)
    exec_fn = exec_fn or _exec_on_worker
    if max_retries is None:
        max_retries = fleet.max_retries
    if stale_timeout is None:
        stale_timeout = fleet.stale_timeout
    if poll_interval is None:
        poll_interval = fleet.poll_interval

    # Resume: items already done in a previous run keep their stored result.
    results: dict[str, dict] = {}
    for it in items:
        entry = state.get(it.item_id)
        if entry is not None and entry["status"] == "done" and entry.get("result"):
            results[it.item_id] = entry["result"]
    pending = [it for it in items if it.item_id not in results]

    lock = threading.Lock()
    in_flight: dict[str, tuple[Worker, Future]] = {}
    pool = ThreadPoolExecutor(
        max_workers=max(1, sum(w.max_jobs for w in fleet.workers)))
    try:
        while True:
            with lock:
                # Settle finished items.
                for iid in list(in_flight):
                    worker, fut = in_flight[iid]
                    if not fut.done():
                        continue
                    del in_flight[iid]
                    io = fut.result()
                    scheduler.release(worker, by_id[iid])
                    if io.get("status") == "ok":
                        state.mark_done(iid, io)
                        results[iid] = io
                    elif state.retry_count(iid) < max_retries:
                        # Bounded per-item retry: requeue and dispatch again.
                        state.requeue_with_retry(iid)
                        pending.append(by_id[iid])
                    else:
                        state.mark_failed(iid, io.get("error") or "worker-exec failed")
                        results[iid] = io
                # Requeue stale claims (a worker died mid-item). Items still
                # handled by a live thread are excluded (long stages such as
                # HADDOCK3 legitimately run for hours).
                state.requeue_stale(stale_timeout,
                                    exclude=frozenset(in_flight))
                # Dispatch every ready item that fits a worker.
                progressed = False
                for it in list(pending):
                    if not all(d in results for d in it.depends_on):
                        continue
                    worker = scheduler.assign(it)
                    if worker is None:
                        continue
                    if not state.claim(it.item_id, worker.name):
                        continue
                    scheduler.commit(worker, it)
                    pending.remove(it)
                    in_flight[it.item_id] = (worker, pool.submit(
                        _safe_run_item, worker, it, run_dir, config,
                        timeout, exec_fn))
                    progressed = True
                if not pending and not in_flight:
                    break
                if not progressed and not in_flight:
                    # Deadlock: nothing ready can be placed and nothing is
                    # in flight (unsatisfiable deps or no capacity).
                    for it in pending:
                        state.mark_failed(it.item_id, "not scheduled (no capacity / deps)")
                        results[it.item_id] = {"status": "error",
                                               "error": "not scheduled"}
                    pending = []
                    break
            if pending or in_flight:
                time.sleep(poll_interval)
    finally:
        pool.shutdown(wait=True)
    return results


# ---------------------------------------------------------------------------
# MSA precompute across the fleet
# ---------------------------------------------------------------------------

def run_msa_items(sequences: dict[str, str], fleet: FleetConfig, run_dir: Path,
                  config: Config, cache_root: Path, db_prefixes: list[str],
                  hhblits: str, n_cpu: int = 8, timeout: float = 3600.0,
                  exec_fn: Callable | None = None) -> dict[str, str]:
    """Fill the MSA cache by dispatching one ``msa`` item per unique sequence.

    ``sequences`` maps a label to a one-letter sequence. ``db_prefixes`` is
    the list of HHblits DB prefixes to search (one HHblits run searches all
    of them). Labels sharing a sequence (same MSA-cache key) collapse to
    one item. Returns ``{label: "cached" | "new" | "error: <msg>"}`` (same
    shape as ``msa_precompute.precompute``) so callers can use it as a
    drop-in.
    """
    from pifbif import msa_cache
    if isinstance(db_prefixes, str):
        db_prefixes = [db_prefixes]
    # Group labels by cache key: one HHblits search per unique sequence.
    by_key: dict[str, list[str]] = {}
    results: dict[str, str] = {}
    for label, seq in sequences.items():
        key = msa_cache.msa_key(seq, db_prefixes)
        if msa_cache.cached_msa(cache_root, key) is not None:
            results[label] = "cached"
        else:
            by_key.setdefault(key, []).append(label)
    if not by_key:
        return results

    items: list[Item] = []
    for key, labels in by_key.items():
        item_id = f"msa_{key}"
        items.append(Item(
            item_id=item_id, kind="msa", cores=n_cpu, gpus=0,
            payload={
                "workdir": str(Path(run_dir) / "msa_items" / key),
                "sequence": sequences[labels[0]],
                "label": labels[0],
                "db_prefixes": list(db_prefixes),
                "db_prefix": db_prefixes[0],  # backward-compat
                "cache_root": str(cache_root),
                "hhblits": hhblits,
                "n_cpu": n_cpu,
                "timeout": timeout,
            },
        ))
    state = ItemState(run_dir)
    # A previous run may have marked an item "done" whose cache entry no
    # longer exists (that is exactly why it is in ``by_key``): requeue it so
    # it is actually re-run instead of seeded as a stale success.
    for it in items:
        entry = state.get(it.item_id)
        if entry is not None and entry["status"] == "done":
            state.requeue(it.item_id)
    io_by_item = run_all(items, fleet, run_dir, config, state=state,
                          exec_fn=exec_fn)
    for key, labels in by_key.items():
        io = io_by_item.get(f"msa_{key}", {})
        if io.get("status") == "ok":
            status = "new"
        else:
            status = io.get("error") or "error: msa item failed"
        for lbl in labels:
            results[lbl] = status
    return results


# ---------------------------------------------------------------------------
# Preflight (fleet-check)
# ---------------------------------------------------------------------------

def _local_checks(fleet: FleetConfig, config: Config) -> dict:
    """Best-effort local capability report (no ssh)."""
    import shutil
    info: dict[str, Any] = {"cores": os.cpu_count() or 0, "gpus": 0, "load": None,
                            "envs": {}, "db_cache": {}}
    try:
        with open("/proc/loadavg") as fh:
            info["load"] = fh.read().split()[:3]
    except OSError:
        pass
    # GPUs: count nvidia devices if nvidia-smi is available.
    if shutil.which("nvidia-smi"):
        try:
            out = subprocess.run(["nvidia-smi", "--query-gpu=index",
                                  "--format=csv,noheader"],
                                 capture_output=True, text=True, timeout=20).stdout
            info["gpus"] = len([line for line in out.splitlines() if line.strip()])
        except (subprocess.SubprocessError, OSError):
            pass
    # conda envs (the union of envs any worker may need)
    try:
        out = subprocess.run(["conda", "env", "list"], capture_output=True,
                             text=True, timeout=60).stdout
        envs = {line.split()[0] for line in out.splitlines() if line.strip()}
        info["envs"] = {e: (e in envs) for e in _all_envs(fleet)}
    except (subprocess.SubprocessError, OSError):
        info["envs"] = {}
    # db_cache presence: only the local worker's own staged DB matters here.
    for w in fleet.workers:
        if w.db_cache and worker_is_local(w):
            info["db_cache"][w.name] = Path(w.db_cache + "_hhm.ffdata").exists()
    return info


def _all_envs(fleet: FleetConfig) -> list[str]:
    envs: list[str] = []
    for w in fleet.workers:
        for e in w.envs:
            if e not in envs:
                envs.append(e)
    return envs


def fleet_check(fleet: FleetConfig, config: Config,
                exec_fn: Callable | None = None) -> list[dict]:
    """Preflight report: one entry per worker.

    For the local worker the checks run in-process; for remote workers the
    same checks run over SSH (via ``worker-exec --check``). Each entry has
    ``ok`` (bool) and a ``checks`` dict. A worker is ``ok`` when it is
    reachable and every required conda env is present.
    """
    exec_fn = exec_fn or _exec_on_worker
    report: list[dict] = []
    for w in fleet.workers:
        entry: dict[str, Any] = {"name": w.name, "ssh": w.ssh,
                                 "ok": True, "checks": {}}
        if worker_is_local(w):
            info = _local_checks(fleet, config)
            entry["checks"] = info
            entry["ok"] = all(info["envs"].values()) if info["envs"] else True
        else:
            # Remote: ask the worker to run its own local checks.
            argv = [w.worker_python(), "-m", "pifbif", "worker-exec", "--check"]
            try:
                proc = exec_fn(w, argv, timeout=60)
                if proc.returncode != 0:
                    entry["ok"] = False
                    entry["checks"]["error"] = (proc.stderr or proc.stdout)[-500:]
                else:
                    entry["checks"] = json.loads(proc.stdout or "{}")
                    envs = entry["checks"].get("envs", {})
                    entry["ok"] = all(envs.values()) if envs else True
            except (subprocess.SubprocessError, OSError, json.JSONDecodeError) as exc:
                entry["ok"] = False
                entry["checks"]["error"] = str(exc)
        report.append(entry)
    return report


def fleet_check_ok(report: list[dict]) -> bool:
    return all(e["ok"] for e in report)
