"""msa_precompute tests (offline, 1.5).

Covers the HHblits precompute core: one search per unique sequence,
cache population, idempotency (cached entries skipped), error isolation,
parallel execution, and the hhblits binary resolution. The hhblits
subprocess is faked throughout.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pifbif.msa_cache as msa_cache_mod
import pifbif.msa_precompute as msa_precompute_mod

# The conftest offline stub replaces msa_precompute.precompute suite-wide
# (no HHblits subprocesses); capture the real implementation at import time
# (before any stub is active) so these unit tests exercise the actual code.
_REAL_PRECOMPUTE = msa_precompute_mod.precompute

DB = "/db/UniRef30_2021_03"


def _fake_hhblits(monkeypatch, calls: list, fail_labels=(), no_a3m_labels=()):
    """Fake subprocess.run: writes an a3m at -oa3m (unless told not to).

    The query label is read from the FASTA header (-i file), so tests can
    address individual searches.
    """
    def fake_run(cmd, **kwargs):
        calls.append(list(cmd))
        i = cmd.index("-i")
        query = Path(cmd[i + 1]).read_text().splitlines()[0][1:]
        if query in fail_labels:
            return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="boom")
        if query in no_a3m_labels:
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        j = cmd.index("-oa3m")
        Path(cmd[j + 1]).write_text(f">{query}\nACDE\n")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(msa_precompute_mod.subprocess, "run", fake_run)


def test_precompute_runs_one_search_per_unique_sequence(tmp_path, monkeypatch):
    calls: list = []
    _fake_hhblits(monkeypatch, calls)
    # p1 and p2 share a sequence -> one search, two labels
    seqs = {"p1": "ACDEFG", "p2": "ACDEFG", "p3": "KLMN"}
    results = _REAL_PRECOMPUTE(tmp_path, seqs, DB, "/fake/hhblits")
    assert results == {"p1": "new", "p2": "new", "p3": "new"}
    assert len(calls) == 2
    key = msa_cache_mod.msa_key("ACDEFG", DB)
    assert msa_cache_mod.cached_msa(tmp_path, key) is not None
    # the search used the PPLM-Contact parameters
    cmd = calls[0]
    assert cmd[0] == "/fake/hhblits"
    assert "-d" in cmd and cmd[cmd.index("-d") + 1] == DB
    assert "-n" in cmd and cmd[cmd.index("-n") + 1] == "3"


def test_precompute_skips_cached_entries(tmp_path, monkeypatch):
    calls: list = []
    _fake_hhblits(monkeypatch, calls)
    key = msa_cache_mod.msa_key("ACDEFG", DB)
    seed = tmp_path / "seed.a3m"
    seed.write_text(">q\nACDE\n")
    msa_cache_mod.store_msa(tmp_path, key, seed)
    results = _REAL_PRECOMPUTE(
        tmp_path, {"p1": "ACDEFG", "p2": "KLMN"}, DB, "/fake/hhblits")
    assert results["p1"] == "cached"
    assert results["p2"] == "new"
    assert len(calls) == 1  # only the uncached sequence was searched


def test_precompute_all_cached_is_a_noop(tmp_path, monkeypatch):
    calls: list = []
    _fake_hhblits(monkeypatch, calls)
    key = msa_cache_mod.msa_key("ACDEFG", DB)
    seed = tmp_path / "seed.a3m"
    seed.write_text(">q\nACDE\n")
    msa_cache_mod.store_msa(tmp_path, key, seed)
    results = _REAL_PRECOMPUTE(
        tmp_path, {"p1": "ACDEFG"}, DB, "/fake/hhblits")
    assert results == {"p1": "cached"}
    assert calls == []


def test_precompute_error_isolation(tmp_path, monkeypatch):
    calls: list = []
    # the fake reads the query from the FASTA header, which is the label
    _fake_hhblits(monkeypatch, calls, fail_labels={"bad1"},
                  no_a3m_labels={"bad2"})
    results = _REAL_PRECOMPUTE(
        tmp_path, {"ok": "ACDEFG", "bad1": "BAD1", "bad2": "BAD2"},
        DB, "/fake/hhblits")
    assert results["ok"] == "new"
    assert results["bad1"].startswith("error")
    assert results["bad2"] == "error: hhblits produced no a3m"
    # failed searches leave no cache entry behind
    assert msa_cache_mod.cached_msa(
        tmp_path, msa_cache_mod.msa_key("BAD1", DB)) is None
    assert msa_cache_mod.cached_msa(
        tmp_path, msa_cache_mod.msa_key("BAD2", DB)) is None


def test_precompute_parallel(tmp_path, monkeypatch):
    calls: list = []
    _fake_hhblits(monkeypatch, calls)
    seqs = {f"p{i}": "ACDEFG" * (i + 1) for i in range(4)}
    results = _REAL_PRECOMPUTE(
        tmp_path, seqs, DB, "/fake/hhblits", n_cpu=2, parallel=4)
    assert all(v == "new" for v in results.values())
    assert len(calls) == 4
    for cmd in calls:
        assert cmd[cmd.index("-cpu") + 1] == "2"


def test_default_hhblits_env_override(tmp_path, monkeypatch):
    monkeypatch.setenv("PIFBIF_HH_SUITE", "/custom/suite")
    assert msa_precompute_mod.default_hhblits() == "/custom/suite/hhblits"
    monkeypatch.delenv("PIFBIF_HH_SUITE")
    assert msa_precompute_mod.default_hhblits() == \
        str(Path.home() / "programs" / "hh-suite" / "build" / "src" / "hhblits")
