"""Precompute HHblits MSAs for a set of sequences into the MSA cache.

The contact stage's HHblits search is the pipeline's bottleneck; the MSA
cache (msa_cache.py) makes each unique protein pay that cost once. This
module fills the cache up front — e.g. for every unique protein in a
benchmark batch — so every downstream stage (BOLTZ2 with real MSAs,
PPLM-Contact) starts from a warm cache and the whole run is
MSA-consistent: every BOLTZ2 model is built from a real MSA, and the
contact stage skips HHblits entirely.

The HHblits invocation mirrors run_pplm-contact.py step 1 exactly:

    hhblits -i <fasta> -d <db_prefix> -cpu <N> -oa3m <out.a3m> \
            -n 3 -e 0.001 -id 99 -cov 0.4

so cached entries are bit-for-bit what the contact stage would produce.
"""
from __future__ import annotations

import logging
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from pifbif import msa_cache

log = logging.getLogger("pifbif.msa_precompute")


def default_hhblits() -> str:
    """Path of the hhblits binary (PIFBIF_HH_SUITE override, else the
    shared-Lustre hh-suite build — same default as pplm_contact/config.py)."""
    suite = os.environ.get(
        "PIFBIF_HH_SUITE",
        "/lustre/BIF/nobackup/roseg001/programs/hh-suite/build/src")
    return str(Path(suite) / "hhblits")


def msa_db_prefixes(settings: dict) -> list[str]:
    """Resolve the HHblits DB prefix(es) to search from ``settings``.

    Reads the ``msa_dbs`` list setting (a list of DB prefixes — one HHblits
    run searches all of them via repeated ``-d``). Falls back to the single
    ``uniref30`` setting (or ``$PIFBIF_UNIREF30``, or the shared-Lustre
    default) when ``msa_dbs`` is absent or empty, so existing single-DB
    configurations keep working unchanged.
    """
    dbs = settings.get("msa_dbs")
    if isinstance(dbs, (list, tuple)) and dbs:
        return [str(p) for p in dbs]
    single = str(settings.get("uniref30")
                 or os.environ.get("PIFBIF_UNIREF30")
                 or msa_cache.DEFAULT_UNIREF30_PREFIX)
    return [single]


def precompute(cache_root: Path, sequences: dict[str, str],
               db_prefixes: list[str], hhblits: str, n_cpu: int = 8,
               parallel: int = 4, timeout: float = 3600.0,
               max_cores: int = 16) -> dict[str, str]:
    """Run HHblits for every sequence without a complete cache entry.

    ``sequences`` maps a label (record id / UniProt) to the one-letter
    sequence. ``db_prefixes`` is the list of HHblits DB prefixes to search
    (one HHblits run searches all of them via repeated ``-d``). Labels
    sharing a sequence (same cache key) pay for one search. Returns
    ``{label: "cached" | "new" | "error: <msg>"}``.

    Searches run in ``parallel`` threads (each a blocking subprocess);
    each HHblits search is given ``n_cpu`` cores and at most ``timeout``
    seconds (a stuck search fails the label instead of blocking the whole
    pass / fleet item forever). The total core budget is capped at
    ``max_cores`` (``parallel × n_cpu``): when the product exceeds it,
    ``n_cpu`` is reduced so a serial precompute pass does not grab the whole
    node (the default 4×8 = 32 cores is too aggressive for a serial run).
    """
    if isinstance(db_prefixes, str):
        db_prefixes = [db_prefixes]
    if parallel > 0 and max_cores > 0:
        n_cpu = max(1, min(n_cpu, max_cores // parallel))
    results: dict[str, str] = {}
    # Group labels by cache key: one HHblits search per unique sequence.
    by_key: dict[str, list[tuple[str, str]]] = {}
    for label, seq in sequences.items():
        key = msa_cache.msa_key(seq, db_prefixes)
        if msa_cache.cached_msa(cache_root, key) is None:
            by_key.setdefault(key, []).append((label, seq))
        else:
            results[label] = "cached"
    if not by_key:
        return results

    jobs: list[tuple[str, str, str]] = [
        (key, items[0][0], items[0][1]) for key, items in by_key.items()]
    if parallel <= 1:
        for key, label, seq in jobs:
            status = search_one(cache_root, key, label, seq, db_prefixes,
                                hhblits, n_cpu, timeout=timeout)
            for lbl, _s in by_key[key]:
                results[lbl] = status
    else:
        with ThreadPoolExecutor(max_workers=parallel) as pool:
            futs = {pool.submit(search_one, cache_root, key, label, seq,
                                db_prefixes, hhblits, n_cpu, timeout=timeout): key
                    for key, label, seq in jobs}
            for fut in as_completed(futs):
                key = futs[fut]
                status = fut.result()
                for lbl, _s in by_key[key]:
                    results[lbl] = status
    return results


def search_one(cache_root: Path, key: str, label: str, seq: str,
               db_prefixes: list[str], hhblits: str, n_cpu: int,
               timeout: float = 3600.0) -> str:
    """Run one HHblits search for a single sequence and store the MSA.

    ``db_prefixes`` is the list of HHblits DB prefixes to search (one HHblits
    run searches all of them via repeated ``-d``). Returns ``"cached"``
    (already present), ``"new"``, or ``"error: <msg>"``. This is the unit of
    work the fleet dispatches as an ``msa`` item. The search is bounded by
    ``timeout`` seconds (0 = no timeout) so a stuck HHblits process fails
    this label instead of hanging the whole precompute pass or fleet item
    forever.
    """
    if isinstance(db_prefixes, str):
        db_prefixes = [db_prefixes]
    if msa_cache.cached_msa(cache_root, key) is not None:
        return "cached"
    work = Path(cache_root) / "msa" / key
    work.mkdir(parents=True, exist_ok=True)
    safe = "".join(c for c in label if c.isalnum() or c in "_-")[:64] or "seq"
    fasta = work / f"query.{safe}.fasta"
    a3m = work / f"search.{safe}.a3m"
    fasta.write_text(f">{label}\n{seq}\n")
    cmd = [hhblits, "-i", str(fasta)]
    for p in db_prefixes:
        cmd += ["-d", p]
    cmd += ["-cpu", str(n_cpu), "-oa3m", str(a3m),
            "-n", "3", "-e", "0.001", "-id", "99", "-cov", "0.4"]
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True,
                       timeout=timeout or None)
    except (subprocess.CalledProcessError, subprocess.TimeoutExpired,
            OSError) as exc:
        return f"error: {exc}"
    if not a3m.is_file() or a3m.stat().st_size == 0:
        return "error: hhblits produced no a3m"
    msa_cache.store_msa(cache_root, key, a3m)
    fasta.unlink(missing_ok=True)
    # hhblits also writes the query as <fasta stem>.hhr
    fasta.with_suffix(".hhr").unlink(missing_ok=True)
    a3m.unlink(missing_ok=True)
    return "new"
