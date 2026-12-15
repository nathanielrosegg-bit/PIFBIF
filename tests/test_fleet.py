"""Fleet layer tests (offline).

Covers the multi-server fleet infrastructure (Phase 3):

* ``Worker`` / ``FleetConfig`` parsing from the ``fleet:`` section;
* hostname-based locality (a shared ``.pifbif.yaml`` works from either node);
* ``ItemState`` atomic claiming / done / failed / stale requeue (flock);
* ``Scheduler`` capacity + GPU-aware assignment;
* ``run_all`` dispatch across workers (faked ``_exec_on_worker``);
* ``execute_item`` for ``msa`` and ``stage`` items (faked search_one / run_step);
* ``fleet_check`` preflight (faked ``_exec_on_worker``).
"""
from __future__ import annotations

import json
import subprocess
import threading
import time
from pathlib import Path

import pytest

import pifbif.adapter as adapter_mod
import pifbif.fleet as fleet
import pifbif.msa_precompute as msa_precompute_mod
from pifbif.config import Config
from pifbif.models import ProteinRecord, Query

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

def test_worker_from_dict():
    w = fleet.Worker.from_dict({
        "name": "woese", "ssh": None, "cores": 128, "gpus": 2,
        "db_cache": "/dev/shm/uniref30/UniRef30_2021_03", "max_jobs": 4,
        "envs": ["BOLTZ2", "PPLM"],
    })
    assert w.name == "woese" and w.ssh is None
    assert w.cores == 128 and w.gpus == 2 and w.max_jobs == 4
    # a single-string db_cache is normalized to a one-element list
    assert w.db_cache == ["/dev/shm/uniref30/UniRef30_2021_03"]
    assert w.db_cache_list == ["/dev/shm/uniref30/UniRef30_2021_03"]
    assert w.envs == ["BOLTZ2", "PPLM"]
    assert w.is_local


def test_fleet_config_from_user_settings():
    fc = fleet.FleetConfig.from_user_settings({
        "fleet": {
            "scheduler": "capacity",
            "msa_cache_dir": "/x/msa",
            "workers": [
                {"name": "woese", "ssh": None, "cores": 128, "gpus": 2,
                 "max_jobs": 4, "envs": ["BOLTZ2"]},
                {"name": "handelsman", "ssh": "handelsman", "cores": 128,
                 "gpus": 0, "max_jobs": 8, "envs": ["BOLTZ2"]},
            ],
        }
    })
    assert fc.enabled
    assert len(fc.workers) == 2
    assert fc.scheduler == "capacity"
    assert fc.msa_cache_dir == "/x/msa"
    assert fc.worker("handelsman").gpus == 0


def test_fleet_config_disabled_when_empty():
    fc = fleet.FleetConfig.from_user_settings({})
    assert not fc.enabled
    fc2 = fleet.FleetConfig.from_user_settings({"fleet": {"workers": []}})
    assert not fc2.enabled


def test_fleet_config_scale_defaults():
    """The scale knobs have the documented defaults."""
    fc = fleet.FleetConfig()
    assert fc.max_retries == 2
    assert fc.gpu_headroom_weight == 10.0
    assert fc.poll_interval == 0.2
    assert fc.stale_timeout == 3600.0


def test_fleet_config_from_user_settings_scale():
    """The scale knobs are read from the fleet: section."""
    fc = fleet.FleetConfig.from_user_settings({
        "fleet": {
            "max_retries": 5,
            "gpu_headroom_weight": 3.5,
            "poll_interval": 0.5,
            "stale_timeout": 7200,
            "workers": [{"name": "w", "ssh": None, "cores": 8}],
        }
    })
    assert fc.max_retries == 5
    assert fc.gpu_headroom_weight == 3.5
    assert fc.poll_interval == 0.5
    assert fc.stale_timeout == 7200.0


def test_worker_is_local_by_hostname(monkeypatch):
    import socket
    monkeypatch.setattr(socket, "gethostname", lambda: "woese.bioinformatics.nl")
    local = fleet.Worker(name="woese", ssh="woese.bioinformatics.nl")
    remote = fleet.Worker(name="handelsman", ssh="handelsman")
    null_local = fleet.Worker(name="local", ssh=None)
    assert fleet.worker_is_local(local)
    assert not fleet.worker_is_local(remote)
    assert fleet.worker_is_local(null_local)
    # explicit hostname argument wins
    assert fleet.worker_is_local(remote, hostname="handelsman")
    assert not fleet.worker_is_local(local, hostname="handelsman")


def test_local_worker_resolution(monkeypatch):
    import socket
    monkeypatch.setattr(socket, "gethostname", lambda: "handelsman")
    fc = fleet.FleetConfig(workers=[
        fleet.Worker(name="woese", ssh="woese.bioinformatics.nl"),
        fleet.Worker(name="handelsman", ssh="handelsman"),
    ])
    assert fc.local_worker().name == "handelsman"


# ---------------------------------------------------------------------------
# ItemState
# ---------------------------------------------------------------------------

def _state(tmp_path: Path) -> fleet.ItemState:
    return fleet.ItemState(tmp_path / "fleet")


def test_item_state_init_and_claim(tmp_path):
    st = _state(tmp_path)
    items = [fleet.Item("a", "stage"), fleet.Item("b", "msa")]
    st.init(items)
    assert st.pending() == ["a", "b"]
    assert st.claim("a", "woese") is True
    assert st.claim("a", "handelsman") is False  # already claimed
    assert st.claim("b", "handelsman") is True
    entry = st.get("a")
    assert entry["status"] == "claimed" and entry["worker"] == "woese"


def test_item_state_done_failed(tmp_path):
    st = _state(tmp_path)
    st.init([fleet.Item("a", "stage")])
    st.claim("a", "woese")
    st.mark_done("a", {"status": "ok"})
    assert st.get("a")["status"] == "done"
    assert st.get("a")["result"] == {"status": "ok"}
    assert st.all_settled()
    # a done item cannot be re-claimed
    assert st.claim("a", "woese") is False


def test_item_state_failed_reclaimable(tmp_path):
    st = _state(tmp_path)
    st.init([fleet.Item("a", "stage")])
    st.claim("a", "woese")
    st.mark_failed("a", "boom")
    assert st.get("a")["status"] == "failed"
    # failed items can be re-claimed (requeue)
    assert st.claim("a", "handelsman") is True
    assert st.get("a")["worker"] == "handelsman"


def test_item_state_requeue_stale(tmp_path):
    st = _state(tmp_path)
    st.init([fleet.Item("a", "stage")])
    st.claim("a", "woese")
    # backdate the claim so it is stale
    data = st._read()
    data["items"]["a"]["claimed_at"] = time.time() - 7200
    st._write(data)
    requeued = st.requeue_stale(timeout=3600)
    assert requeued == ["a"]
    assert st.get("a")["status"] == "pending"
    assert st.get("a")["worker"] is None
    # fresh claims are not requeued
    st.claim("a", "woese")
    assert st.requeue_stale(timeout=3600) == []


def test_item_state_init_idempotent(tmp_path):
    st = _state(tmp_path)
    st.init([fleet.Item("a", "stage")])
    st.claim("a", "woese")
    st.mark_done("a", {"status": "ok"})
    # re-init must not reset a settled item
    st.init([fleet.Item("a", "stage")])
    assert st.get("a")["status"] == "done"


# ---------------------------------------------------------------------------
# Scheduler
# ---------------------------------------------------------------------------

def _fleet() -> fleet.FleetConfig:
    return fleet.FleetConfig(workers=[
        fleet.Worker(name="gpu", cores=16, gpus=2, max_jobs=2),
        fleet.Worker(name="cpu", cores=64, gpus=0, max_jobs=8),
    ])


def test_scheduler_prefers_gpu_worker_for_gpu_item():
    sched = fleet.Scheduler(_fleet())
    item = fleet.Item("x", "stage", cores=4, gpus=1)
    w = sched.assign(item)
    assert w is not None and w.name == "gpu"


def test_scheduler_cpu_item_goes_to_cpu_worker():
    sched = fleet.Scheduler(_fleet())
    # a large CPU item that fits cpu (64 cores) but not gpu (16 cores)
    item = fleet.Item("x", "stage", cores=32, gpus=0)
    w = sched.assign(item)
    assert w is not None and w.name == "cpu"


def test_scheduler_respects_max_jobs():
    sched = fleet.Scheduler(_fleet())
    item = fleet.Item("x", "stage", cores=4, gpus=1)
    w1 = sched.assign(item)
    sched.commit(w1, item)
    w2 = sched.assign(item)
    sched.commit(w2, item)
    # gpu worker now at max_jobs=2 -> next GPU item must go elsewhere or None
    w3 = sched.assign(item)
    assert w3 is None  # gpu full, cpu has no GPUs


def test_scheduler_release_frees_capacity():
    sched = fleet.Scheduler(_fleet())
    item = fleet.Item("x", "stage", cores=4, gpus=1)
    w = sched.assign(item)
    sched.commit(w, item)
    assert sched.assign(item) is not None  # still room (max_jobs=2)
    sched.release(w, item)
    assert sched.assign(item) is not None


def test_scheduler_no_capacity_returns_none():
    sched = fleet.Scheduler(fleet.FleetConfig(workers=[
        fleet.Worker(name="tiny", cores=2, gpus=0, max_jobs=1),
    ]))
    assert sched.assign(fleet.Item("x", "stage", cores=8, gpus=0)) is None
    assert sched.assign(fleet.Item("x", "stage", cores=1, gpus=1)) is None


def test_scheduler_gpu_weight_is_configurable():
    """A higher gpu_headroom_weight makes free GPUs dominate the score.

    gpuA has fewer free cores (12) but one more free GPU than gpuB (60 free
    cores, 0 free GPUs). At the default 10x weight the core headroom wins
    (gpuB: 60 > gpuA: 12 + 10*1 = 22); at 100x the free GPU wins
    (gpuA: 12 + 100*1 = 112 > gpuB: 60).
    """
    workers = [
        fleet.Worker(name="gpuA", cores=16, gpus=2, max_jobs=4),
        fleet.Worker(name="gpuB", cores=64, gpus=1, max_jobs=4),
    ]
    item = fleet.Item("x", "stage", cores=4, gpus=1)

    sched_default = fleet.Scheduler(fleet.FleetConfig(workers=workers))
    w = sched_default.assign(item)
    assert w is not None and w.name == "gpuB"

    sched_heavy = fleet.Scheduler(
        fleet.FleetConfig(workers=workers, gpu_headroom_weight=100.0))
    w = sched_heavy.assign(item)
    assert w is not None and w.name == "gpuA"


# ---------------------------------------------------------------------------
# run_all (faked exec)
# ---------------------------------------------------------------------------

def _fake_exec_factory(results_by_item: dict):
    """Return an exec_fn that writes io.json for each item's workdir.

    The payload file is named ``<item_id>.json`` and holds ``item.to_dict()``
    (the full item; the step payload is under ``"payload"``).
    """
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        # argv = [py, -m, pifbif, worker-exec, <payload_path>]
        payload_path = Path(argv[-1])
        item_id = payload_path.stem
        payload = json.loads(payload_path.read_text())["payload"]
        io = results_by_item.get(item_id, {"status": "ok", "outputs": {}})
        workdir = Path(payload.get("workdir", ""))
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps(io))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
    return fake_exec


def test_run_all_dispatches_and_collects(tmp_path):
    run_dir = tmp_path / "fleet"
    items = [
        fleet.Item("a", "stage", cores=4, gpus=1,
                   payload={"workdir": str(tmp_path / "w_a"), "plugin": "boltz2"}),
        fleet.Item("b", "stage", cores=4, gpus=1,
                   payload={"workdir": str(tmp_path / "w_b"), "plugin": "boltz2"}),
    ]
    fc = fleet.FleetConfig(workers=[
        fleet.Worker(name="gpu", cores=16, gpus=2, max_jobs=4),
    ])
    results = fleet.run_all(items, fc, run_dir, Config.load(),
                            exec_fn=_fake_exec_factory({
                                "a": {"status": "ok"}, "b": {"status": "ok"}}))
    assert results["a"]["status"] == "ok"
    assert results["b"]["status"] == "ok"
    st = fleet.ItemState(run_dir)
    assert st.all_settled()
    assert st.get("a")["status"] == "done"


def test_run_all_records_failure(tmp_path):
    run_dir = tmp_path / "fleet"
    items = [fleet.Item("a", "stage", cores=4, gpus=1,
                        payload={"workdir": str(tmp_path / "w_a"), "plugin": "boltz2"})]
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="gpu", cores=16, gpus=2, max_jobs=4)])
    results = fleet.run_all(items, fc, run_dir, Config.load(),
                            exec_fn=_fake_exec_factory({"a": {"status": "error", "error": "boom"}}))
    assert results["a"]["status"] == "error"
    st = fleet.ItemState(run_dir)
    assert st.get("a")["status"] == "failed"
    assert st.get("a")["error"] == "boom"


def _always_fail_exec(counter: dict):
    """An exec_fn that always writes an error io.json and counts invocations."""
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        payload = json.loads(payload_path.read_text())["payload"]
        counter["n"] = counter.get("n", 0) + 1
        workdir = Path(payload.get("workdir", ""))
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps(
            {"status": "error", "error": "always fails"}))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
    return fake_exec


def test_run_all_bounded_retry(tmp_path):
    """A failing item is retried up to max_retries times, then marked failed.

    max_retries=2 -> 3 total attempts (1 initial + 2 retries).
    """
    run_dir = tmp_path / "fleet"
    items = [fleet.Item("a", "stage", cores=4, gpus=1,
                        payload={"workdir": str(tmp_path / "w_a"), "plugin": "boltz2"})]
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="gpu", cores=16, gpus=2, max_jobs=4)],
                           max_retries=2)
    counter: dict = {}
    results = fleet.run_all(items, fc, run_dir, Config.load(),
                            exec_fn=_always_fail_exec(counter))
    assert results["a"]["status"] == "error"
    assert counter["n"] == 3  # 1 initial + 2 retries
    st = fleet.ItemState(run_dir)
    assert st.get("a")["status"] == "failed"
    assert st.get("a")["error"] == "always fails"
    assert st.get("a")["retries"] == 2


def test_run_all_no_retry_when_max_retries_zero(tmp_path):
    """max_retries=0 -> the item runs once and is marked failed immediately."""
    run_dir = tmp_path / "fleet"
    items = [fleet.Item("a", "stage", cores=4, gpus=1,
                        payload={"workdir": str(tmp_path / "w_a"), "plugin": "boltz2"})]
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="gpu", cores=16, gpus=2, max_jobs=4)],
                           max_retries=0)
    counter: dict = {}
    results = fleet.run_all(items, fc, run_dir, Config.load(),
                            exec_fn=_always_fail_exec(counter))
    assert results["a"]["status"] == "error"
    assert counter["n"] == 1  # no retries
    st = fleet.ItemState(run_dir)
    assert st.get("a")["status"] == "failed"
    assert st.get("a")["retries"] == 0


def test_run_all_retry_succeeds_on_second_attempt(tmp_path):
    """A flaky item (fails once, then succeeds) is retried and ends done."""
    run_dir = tmp_path / "fleet"
    items = [fleet.Item("a", "stage", cores=4, gpus=1,
                        payload={"workdir": str(tmp_path / "w_a"), "plugin": "boltz2"})]
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="gpu", cores=16, gpus=2, max_jobs=4)],
                           max_retries=2)
    calls: dict = {"n": 0}

    def flaky_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        payload = json.loads(payload_path.read_text())["payload"]
        calls["n"] += 1
        workdir = Path(payload.get("workdir", ""))
        workdir.mkdir(parents=True, exist_ok=True)
        io = {"status": "error", "error": "flaky"} if calls["n"] == 1 \
            else {"status": "ok", "outputs": {}}
        (workdir / "io.json").write_text(json.dumps(io))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    results = fleet.run_all(items, fc, run_dir, Config.load(), exec_fn=flaky_exec)
    assert results["a"]["status"] == "ok"
    assert calls["n"] == 2  # failed once, retried once, succeeded
    st = fleet.ItemState(run_dir)
    assert st.get("a")["status"] == "done"
    assert st.get("a")["retries"] == 1


def test_run_all_uses_configured_poll_interval(tmp_path, monkeypatch):
    """run_all sleeps for the configured poll_interval between dispatch polls."""
    sleeps: list[float] = []
    monkeypatch.setattr(fleet.time, "sleep", lambda s: sleeps.append(s))
    run_dir = tmp_path / "fleet"
    items = [fleet.Item("a", "stage", cores=4, gpus=1,
                        payload={"workdir": str(tmp_path / "w_a"), "plugin": "boltz2"})]
    fc = fleet.FleetConfig(workers=[
        fleet.Worker(name="gpu", cores=16, gpus=2, max_jobs=4)],
        poll_interval=0.75)
    fleet.run_all(items, fc, run_dir, Config.load(),
                  exec_fn=_fake_exec_factory({"a": {"status": "ok"}}))
    assert sleeps  # at least one poll happened
    assert all(s == 0.75 for s in sleeps)


def test_run_all_respects_dependencies(tmp_path):
    run_dir = tmp_path / "fleet"
    order: list[str] = []
    items = [
        fleet.Item("b", "stage", cores=1, gpus=0, depends_on=["a"],
                   payload={"workdir": str(tmp_path / "w_b"), "plugin": "pplm"}),
        fleet.Item("a", "stage", cores=1, gpus=0,
                   payload={"workdir": str(tmp_path / "w_a"), "plugin": "pplm"}),
    ]
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        payload = json.loads(payload_path.read_text())["payload"]
        order.append(payload_path.stem)
        workdir = Path(payload["workdir"])
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps({"status": "ok"}))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="cpu", cores=8, gpus=0, max_jobs=4)])
    fleet.run_all(items, fc, run_dir, Config.load(), exec_fn=fake_exec)
    # a must run before b
    assert order.index("a") < order.index("b")


def test_run_all_injects_worker_db_cache(tmp_path):
    run_dir = tmp_path / "fleet"
    seen: dict = {}
    items = [fleet.Item("m", "msa", cores=4, gpus=0,
                        payload={"workdir": str(tmp_path / "w_m"),
                                 "sequence": "ACDEF", "db_prefix": "/lustre/db",
                                 "cache_root": str(tmp_path / "msa")})]
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        payload = json.loads(payload_path.read_text())["payload"]
        seen[payload_path.stem] = payload.get("db_prefix")
        workdir = Path(payload["workdir"])
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps({"status": "ok"}))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="w", cores=8, gpus=0,
                                                 max_jobs=4,
                                                 db_cache="/local/db")])
    fleet.run_all(items, fc, run_dir, Config.load(), exec_fn=fake_exec)
    assert seen["m"] == "/local/db"


# ---------------------------------------------------------------------------
# run_msa_items
# ---------------------------------------------------------------------------

def test_run_msa_items_dispatches_unique_sequences(tmp_path):
    run_dir = tmp_path / "fleet"
    # two labels share a sequence (one item), one unique (second item)
    seqs = {"P1:receptor": "ACDEF", "P2:receptor": "ACDEF", "P1:ligand": "GHIJK"}
    dispatched: list[str] = []
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        payload_path = Path(argv[-1])
        dispatched.append(payload_path.stem)
        workdir = Path(json.loads(payload_path.read_text())["payload"]["workdir"])
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps({"status": "ok"}))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="w", cores=8, gpus=0, max_jobs=8)])
    results = fleet.run_msa_items(seqs, fc, run_dir, Config.load(),
                                  tmp_path / "msa", ["/db"], "/hhblits", n_cpu=4,
                                  exec_fn=fake_exec)
    # two unique sequences -> two items dispatched
    assert len(dispatched) == 2
    # all labels resolve to a status
    assert set(results) == {"P1:receptor", "P2:receptor", "P1:ligand"}
    assert all(v == "new" for v in results.values())


def test_run_msa_items_all_cached(tmp_path, monkeypatch):
    # everything already cached -> no items dispatched
    import pifbif.msa_cache as msa_cache_mod
    monkeypatch.setattr(msa_cache_mod, "cached_msa", lambda root, key: Path("/x/a3m"))
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="w", cores=8, gpus=0, max_jobs=8)])
    results = fleet.run_msa_items({"P1": "ACDEF"}, fc, tmp_path / "fleet",
                                  Config.load(), tmp_path / "msa", ["/db"],
                                  "/hhblits")
    assert results == {"P1": "cached"}


# ---------------------------------------------------------------------------
# execute_item
# ---------------------------------------------------------------------------

def test_execute_item_msa(monkeypatch, tmp_path):
    calls = {}
    def fake_search_one(cache_root, key, label, seq, db_prefixes, hhblits,
                        n_cpu, timeout=3600.0):
        calls["key"] = key
        calls["db_prefixes"] = db_prefixes
        return "new"
    monkeypatch.setattr(msa_precompute_mod, "search_one", fake_search_one)
    item = fleet.Item("m", "msa", payload={
        "workdir": str(tmp_path / "w"), "sequence": "ACDEF", "label": "P1",
        "db_prefix": "/db", "cache_root": str(tmp_path / "msa"), "n_cpu": 4,
    })
    io = fleet.execute_item(item, Config.load())
    assert io["status"] == "ok"
    assert calls["db_prefixes"] == ["/db"]
    assert (tmp_path / "w" / "io.json").exists()


def test_execute_item_stage(monkeypatch, tmp_path):
    captured = {}
    def fake_run_step(plugin, record, config, workdir, inputs=None, settings=None,
                      user_settings=None, upstream=None, overrides=None, context="",
                      extra_env=None, config_path=None):
        captured["plugin"] = plugin.name
        captured["extra_env"] = extra_env
        captured["config_path"] = config_path
        Path(workdir).mkdir(parents=True, exist_ok=True)
        (Path(workdir) / "io.json").write_text(json.dumps({"status": "ok"}))
        return {"status": "ok"}
    monkeypatch.setattr(adapter_mod, "run_step", fake_run_step)
    rec = ProteinRecord(record_id="P1", query=Query(type="accession", value="P1"))
    item = fleet.Item("s", "stage", payload={
        "workdir": str(tmp_path / "w"), "plugin": "boltz2",
        "record_json": rec.to_json(),
        "inputs": {}, "settings": {}, "extra_env": {"PIFBIF_UNIREF30": "/db"},
        "config_path": None,
    })
    io = fleet.execute_item(item, Config.load())
    assert io["status"] == "ok"
    assert captured["plugin"] == "boltz2"
    assert captured["extra_env"] == {"PIFBIF_UNIREF30": "/db"}


# ---------------------------------------------------------------------------
# run_all: concurrency, resume, stale requeue
# ---------------------------------------------------------------------------

def test_run_all_concurrent(tmp_path):
    """Independent items run in parallel (thread pool), not serially."""
    run_dir = tmp_path / "fleet"
    in_flight = 0
    max_in_flight = 0
    lock = threading.Lock()

    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        nonlocal in_flight, max_in_flight
        with lock:
            in_flight += 1
            max_in_flight = max(max_in_flight, in_flight)
        time.sleep(0.3)
        with lock:
            in_flight -= 1
        payload = json.loads(Path(argv[-1]).read_text())["payload"]
        workdir = Path(payload["workdir"])
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps({"status": "ok"}))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    items = [fleet.Item(f"i{n}", "stage", cores=1, gpus=0,
                        payload={"workdir": str(tmp_path / f"w{n}")})
             for n in range(4)]
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="w", cores=8, gpus=0,
                                                  max_jobs=4)])
    results = fleet.run_all(items, fc, run_dir, Config.load(),
                            exec_fn=fake_exec)
    assert all(r["status"] == "ok" for r in results.values())
    # more than one item was in flight at the same time
    assert max_in_flight >= 2


def test_run_all_resume_seeds_done(tmp_path):
    """Items already done in state are seeded into results and not re-run."""
    run_dir = tmp_path / "fleet"
    items = [
        fleet.Item("a", "stage", payload={"workdir": str(tmp_path / "wa")}),
        fleet.Item("b", "stage", payload={"workdir": str(tmp_path / "wb")}),
    ]
    st = fleet.ItemState(run_dir)
    st.init(items)
    st.mark_done("a", {"status": "ok", "outputs": {"x": "y"}})
    seen: list[str] = []

    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        seen.append(Path(argv[-1]).stem)
        payload = json.loads(Path(argv[-1]).read_text())["payload"]
        workdir = Path(payload["workdir"])
        workdir.mkdir(parents=True, exist_ok=True)
        (workdir / "io.json").write_text(json.dumps({"status": "ok"}))
        return subprocess.CompletedProcess(argv, 0, stdout="", stderr="")

    fc = fleet.FleetConfig(workers=[fleet.Worker(name="w", cores=8, gpus=0,
                                                  max_jobs=4)])
    results = fleet.run_all(items, fc, run_dir, Config.load(),
                            exec_fn=fake_exec)
    assert seen == ["b"]  # "a" was seeded, not re-run
    assert results["a"] == {"status": "ok", "outputs": {"x": "y"}}
    assert results["b"]["status"] == "ok"


def test_itemstate_requeue(tmp_path):
    st = fleet.ItemState(tmp_path)
    st.init([fleet.Item("a", "stage", payload={})])
    st.mark_done("a", {"status": "ok"})
    st.requeue("a")
    e = st.get("a")
    assert e["status"] == "pending"
    assert e["result"] is None
    assert e["worker"] is None
    assert e["claimed_at"] is None
    # no-ops: pending item, unknown id
    st.requeue("a")
    assert st.get("a")["status"] == "pending"
    st.requeue("nope")


def test_requeue_stale_excludes_in_flight(tmp_path):
    st = fleet.ItemState(tmp_path)
    st.init([fleet.Item("a", "stage", payload={}),
             fleet.Item("b", "stage", payload={})])
    st.claim("a", "w1")
    st.claim("b", "w2")
    # age both claims beyond the timeout
    data = st._read()
    for iid in ("a", "b"):
        data["items"][iid]["claimed_at"] = time.time() - 9999
    st._write(data)
    # "a" is still handled by a live thread (excluded); "b" is stale
    assert st.requeue_stale(3600, exclude=frozenset({"a"})) == ["b"]
    assert st.get("a")["status"] == "claimed"
    assert st.get("b")["status"] == "pending"
    # without the exclusion, "a" would also be requeued
    st.claim("a", "w1")
    data = st._read()
    data["items"]["a"]["claimed_at"] = time.time() - 9999
    st._write(data)
    assert st.requeue_stale(3600) == ["a"]


# ---------------------------------------------------------------------------
# execute_item: input_globs + gpu_setting
# ---------------------------------------------------------------------------

def _stage_item(payload: dict) -> fleet.Item:
    rec = ProteinRecord(record_id="P1", query=Query(type="accession", value="P1"))
    payload = dict(payload)
    payload.setdefault("record_json", rec.to_json())
    payload.setdefault("inputs", {})
    payload.setdefault("settings", {})
    payload.setdefault("extra_env", {})
    payload.setdefault("config_path", None)
    return fleet.Item("s", "stage", payload=payload)


def test_execute_item_input_globs(monkeypatch, tmp_path):
    captured = {}

    def fake_run_step(plugin, record, config, workdir, inputs=None, settings=None,
                      user_settings=None, upstream=None, overrides=None, context="",
                      extra_env=None, config_path=None):
        captured["inputs"] = inputs
        return {"status": "ok"}
    monkeypatch.setattr(adapter_mod, "run_step", fake_run_step)
    mon_dir = tmp_path / "mon"
    pred = mon_dir / "boltz_results_protein" / "predictions" / "protein"
    pred.mkdir(parents=True)
    (pred / "protein_model_0.pdb").write_text("ATOM\nEND\n")
    item = _stage_item({
        "workdir": str(tmp_path / "w"), "plugin": "pplm",
        "input_globs": {"monA": {"dir": str(mon_dir),
                                 "glob": "*/predictions/*/*_model_0.pdb"}},
    })
    io = fleet.execute_item(item, Config.load())
    assert io["status"] == "ok"
    assert captured["inputs"]["monA"] == str(pred / "protein_model_0.pdb")


def test_execute_item_input_globs_no_match(monkeypatch, tmp_path):
    def fake_run_step(*a, **k):
        raise AssertionError("run_step should not be called")
    monkeypatch.setattr(adapter_mod, "run_step", fake_run_step)
    item = _stage_item({
        "workdir": str(tmp_path / "w"), "plugin": "pplm",
        "input_globs": {"monA": {"dir": str(tmp_path / "empty"),
                                 "glob": "*.pdb"}},
    })
    with pytest.raises(RuntimeError, match="no match"):
        fleet.execute_item(item, Config.load())


def test_execute_item_gpu_setting_cpu(monkeypatch, tmp_path):
    captured = {}

    def fake_run_step(plugin, record, config, workdir, inputs=None, settings=None,
                      user_settings=None, upstream=None, overrides=None, context="",
                      extra_env=None, config_path=None):
        captured["extra_env"] = extra_env
        captured["settings"] = settings
        return {"status": "ok"}
    monkeypatch.setattr(adapter_mod, "run_step", fake_run_step)
    item = _stage_item({
        "workdir": str(tmp_path / "w"), "plugin": "pplm",
        "settings": {"n_cpu": 4, "gpu_id": "0"},
        "gpu_setting": "cpu",
    })
    fleet.execute_item(item, Config.load())
    assert captured["extra_env"]["CUDA_VISIBLE_DEVICES"] == ""
    # cpu: the --gpu_id value is ignored by the binary, leave it untouched
    assert captured["settings"]["gpu_id"] == "0"


def test_execute_item_gpu_setting_pinned(monkeypatch, tmp_path):
    captured = {}

    def fake_run_step(plugin, record, config, workdir, inputs=None, settings=None,
                      user_settings=None, upstream=None, overrides=None, context="",
                      extra_env=None, config_path=None):
        captured["extra_env"] = extra_env
        captured["settings"] = settings
        return {"status": "ok"}
    monkeypatch.setattr(adapter_mod, "run_step", fake_run_step)
    item = _stage_item({
        "workdir": str(tmp_path / "w"), "plugin": "pplm",
        "settings": {"n_cpu": 4, "gpu_id": "0"},
        "gpu_setting": "1",
    })
    fleet.execute_item(item, Config.load())
    assert captured["extra_env"]["CUDA_VISIBLE_DEVICES"] == "1"
    assert captured["settings"]["gpu_id"] == "1"


def test_execute_item_gpu_setting_auto(monkeypatch, tmp_path):
    captured = {}

    def fake_run_step(plugin, record, config, workdir, inputs=None, settings=None,
                      user_settings=None, upstream=None, overrides=None, context="",
                      extra_env=None, config_path=None):
        captured["extra_env"] = extra_env
        captured["settings"] = settings
        return {"status": "ok"}
    monkeypatch.setattr(adapter_mod, "run_step", fake_run_step)
    monkeypatch.setattr(fleet, "_pick_gpu_local", lambda: 2)
    item = _stage_item({
        "workdir": str(tmp_path / "w"), "plugin": "pplm",
        "settings": {"n_cpu": 4, "gpu_id": "0"},
        "gpu_setting": "auto",
    })
    fleet.execute_item(item, Config.load())
    assert captured["extra_env"]["CUDA_VISIBLE_DEVICES"] == "2"
    assert captured["settings"]["gpu_id"] == "2"


def test_pick_gpu_local(monkeypatch):
    def fake_run(cmd, **kw):
        return subprocess.CompletedProcess(
            cmd, 0, stdout="0, 1000\n1, 5000\n2, 2000\n")
    monkeypatch.setattr(subprocess, "run", fake_run)
    assert fleet._pick_gpu_local() == 1  # most free memory


def test_pick_gpu_local_fallback(monkeypatch):
    def fake_run(cmd, **kw):
        raise OSError("no nvidia-smi")
    monkeypatch.setattr(subprocess, "run", fake_run)
    assert fleet._pick_gpu_local() == 0


def test_write_payload_full_item(tmp_path):
    item = fleet.Item("abc", "stage", cores=2, gpus=1,
                      depends_on=["x"], payload={"workdir": "/w"})
    path = fleet.write_payload(tmp_path, item)
    d = json.loads(path.read_text())
    assert d["item_id"] == "abc"
    assert d["kind"] == "stage"
    assert d["payload"] == {"workdir": "/w"}
    assert d["depends_on"] == ["x"]
    assert fleet.Item.from_dict(d) == item


# ---------------------------------------------------------------------------
# fleet_check
# ---------------------------------------------------------------------------

def test_fleet_check_local_and_remote(monkeypatch, tmp_path):
    # Local worker: fake the in-process checks.
    monkeypatch.setattr(fleet, "_local_checks",
                        lambda f, c: {"cores": 8, "gpus": 1, "load": ["1", "1", "1"],
                                      "envs": {"BOLTZ2": True}, "db_cache": {}})
    # Remote worker: fake the ssh exec returning a JSON check.
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        return subprocess.CompletedProcess(
            argv, 0, stdout=json.dumps({"envs": {"BOLTZ2": True}}), stderr="")
    import socket
    monkeypatch.setattr(socket, "gethostname", lambda: "localhost")
    fc = fleet.FleetConfig(workers=[
        fleet.Worker(name="local", ssh=None, envs=["BOLTZ2"]),
        fleet.Worker(name="remote", ssh="remotehost", envs=["BOLTZ2"]),
    ])
    report = fleet.fleet_check(fc, Config.load(), exec_fn=fake_exec)
    assert len(report) == 2
    assert all(e["ok"] for e in report)
    assert fleet.fleet_check_ok(report)


def test_fleet_check_fails_on_missing_env(monkeypatch):
    monkeypatch.setattr(fleet, "_local_checks",
                        lambda f, c: {"cores": 8, "gpus": 0, "load": None,
                                      "envs": {"BOLTZ2": False}, "db_cache": {}})
    import socket
    monkeypatch.setattr(socket, "gethostname", lambda: "localhost")
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="local", ssh=None, envs=["BOLTZ2"])])
    report = fleet.fleet_check(fc, Config.load())
    assert not report[0]["ok"]
    assert not fleet.fleet_check_ok(report)


def test_fleet_check_fails_on_unreachable_remote(monkeypatch):
    import socket
    monkeypatch.setattr(socket, "gethostname", lambda: "localhost")
    def fake_exec(worker, argv, env=None, timeout=None, hostname=None):
        raise OSError("ssh: connection refused")
    fc = fleet.FleetConfig(workers=[fleet.Worker(name="remote", ssh="remotehost", envs=["BOLTZ2"])])
    report = fleet.fleet_check(fc, Config.load(), exec_fn=fake_exec)
    assert not report[0]["ok"]
    assert "error" in report[0]["checks"]
