"""Tests for the vendored sitecustomize HADDOCK3 None-score patches.

The real ``haddock`` package is not installed in the test env, so the
patches are exercised against a minimal fake module tree injected into
``sys.modules`` (restored by monkeypatch afterwards).
"""

import importlib.machinery
import importlib.util
import sys
import types
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parent.parent


def _load_repo_sitecustomize():
    """Load the repo's ``sitecustomize.py`` by path (hermetically).

    A plain ``import sitecustomize`` can resolve to a different module:
    Python auto-imports ``sitecustomize`` at interpreter startup, and some
    interpreters ship their own (e.g. conda bases carry a stdlib
    ``sitecustomize.py`` workaround shim), which then shadows the repo file
    via ``sys.modules``. Loading by path keeps these tests independent of
    the host environment. The module is materialised under the name
    ``sitecustomize`` so patched functions report
    ``__module__ == "sitecustomize"``.
    """
    spec = importlib.util.spec_from_file_location(
        "sitecustomize", _REPO_ROOT / "sitecustomize.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _fake_pdbfile_class():
    class PDBFile:
        def __init__(self, name, score=None):
            self.file_name = name
            self.score = score
            self.clt_id = "-"

        def __lt__(self, other):
            return self.score < other.score

        def __gt__(self, other):
            return self.score > other.score

        def __eq__(self, other):
            return self.score == other.score

        def __hash__(self):
            return id(self)

    return PDBFile


def _install_fake_haddock(monkeypatch):
    """Inject a minimal fake ``haddock`` package tree into sys.modules.

    Returns the (libclust, libontology, clustfcc) modules.
    """
    sitecustomize = _load_repo_sitecustomize()

    haddock = types.ModuleType("haddock")
    libs = types.ModuleType("haddock.libs")
    libclust = types.ModuleType("haddock.libs.libclust")
    libontology = types.ModuleType("haddock.libs.libontology")
    modules = types.ModuleType("haddock.modules")
    analysis = types.ModuleType("haddock.modules.analysis")
    clustfcc_pkg = types.ModuleType("haddock.modules.analysis.clustfcc")
    clustfcc = types.ModuleType("haddock.modules.analysis.clustfcc.clustfcc")

    class _Log:
        def info(self, msg):
            pass

        def warning(self, msg):
            pass

    libclust.log = _Log()
    clustfcc.log = _Log()
    libontology.PDBFile = _fake_pdbfile_class()

    def orig_rank_clusters(clt_dic, threshold):
        score_dic = {}
        for clt_id in clt_dic:
            score_l = [p.score for p in clt_dic[clt_id]]
            score_l.sort()  # TypeError when None mixes with floats
            denom = float(min(threshold, len(score_l)))
            score_dic[clt_id] = sum(score_l[:threshold]) / denom
        return score_dic, sorted(score_dic.items(), key=lambda k: k[1])

    libclust.rank_clusters = orig_rank_clusters

    def orig_write_structure_list(input_models, clustered_models, out_fname):
        structure_list = list(clustered_models)
        structure_list.sort()  # TypeError via PDBFile.__lt__ on None
        return structure_list

    libclust.write_structure_list = orig_write_structure_list

    def orig_write_clustfcc_file(clusters, clt_centers, clt_dic, params,
                                 sorted_score_dic,
                                 output_fname="clustfcc.txt"):
        out = []
        for _cluster_rank, _e in enumerate(sorted_score_dic, start=1):
            cluster_id, _ = _e
            model_score_l = [(e.score, e) for e in clt_dic[cluster_id]]
            model_score_l.sort()  # TypeError: None vs float in tuple
            out.append(cluster_id)
        return out

    clustfcc.write_clustfcc_file = orig_write_clustfcc_file

    for name, mod in {
        "haddock": haddock,
        "haddock.libs": libs,
        "haddock.libs.libclust": libclust,
        "haddock.libs.libontology": libontology,
        "haddock.modules": modules,
        "haddock.modules.analysis": analysis,
        "haddock.modules.analysis.clustfcc": clustfcc_pkg,
        "haddock.modules.analysis.clustfcc.clustfcc": clustfcc,
    }.items():
        monkeypatch.setitem(sys.modules, name, mod)

    sitecustomize._patch_haddock()
    return libclust, libontology, clustfcc


def test_sitecustomize_noop_without_haddock():
    """No haddock in the test env: the patcher is a no-op and idempotent."""
    sitecustomize = _load_repo_sitecustomize()

    sitecustomize._patch_haddock()  # must not raise
    sitecustomize._patch_haddock()  # idempotent


def test_sitecustomize_patches_rank_clusters(monkeypatch):
    libclust, _, _ = _install_fake_haddock(monkeypatch)
    assert getattr(libclust, "_pifbif_patched", False)
    from haddock.libs.libontology import PDBFile

    clt = {
        1: [PDBFile("a", 5.0), PDBFile("b", None)],   # mixed
        2: [PDBFile("c", None), PDBFile("d", None)],  # all unscored
        3: [PDBFile("e", 1.0), PDBFile("f", 2.0)],    # scored
    }
    sd, srt = libclust.rank_clusters(clt, 5)
    assert sd[1] == 5.0          # None excluded from the average
    assert sd[2] == float("inf")  # unscored cluster ranks last
    assert sd[3] == 1.5
    assert [k for k, _ in srt] == [3, 1, 2]


def test_sitecustomize_patches_pdbfile_comparisons(monkeypatch):
    _, libontology, _ = _install_fake_haddock(monkeypatch)
    PDBFile = libontology.PDBFile
    unscored = PDBFile("x", None)
    scored = PDBFile("y", 1.0)
    assert not (unscored < scored)
    assert scored < unscored
    assert scored > unscored
    assert not (unscored > scored)
    # sorting a mixed list no longer raises
    ordered = sorted([unscored, scored, PDBFile("z", 0.5)])
    assert [m.file_name for m in ordered] == ["z", "y", "x"]


def test_sitecustomize_patches_write_structure_list(monkeypatch, tmp_path):
    libclust, libontology, _ = _install_fake_haddock(monkeypatch)
    PDBFile = libontology.PDBFile
    models = [PDBFile("a", None), PDBFile("b", 1.0)]
    out = tmp_path / "s.tsv"
    libclust.write_structure_list(models, models, str(out))
    lines = out.read_text().strip().splitlines()
    # header + 2 rows; the scored model sorts first, the unscored one last
    # and is written as "None"
    assert lines[1].split("\t") == ["1", "b", "1.00", "-"]
    assert lines[2].split("\t") == ["2", "a", "None", "-"]


def test_sitecustomize_patches_write_clustfcc_file(monkeypatch, tmp_path):
    _, libontology, clustfcc = _install_fake_haddock(monkeypatch)
    PDBFile = libontology.PDBFile
    params = {"contact_distance_cutoff": 4.0, "clust_cutoff": 0.5,
              "min_population": 2, "strictness": 0.5}
    out = tmp_path / "c.txt"
    clustfcc.write_clustfcc_file(
        [1, 2],
        {1: PDBFile("c", None), 2: PDBFile("a", 5.0)},
        {1: [PDBFile("c", None), PDBFile("d", None)],
         2: [PDBFile("a", 5.0), PDBFile("b", None)]},
        params,
        [(2, 5.0), (1, float("inf"))],
        str(out),
    )
    txt = out.read_text()
    assert "no scored models" in txt      # cluster 1 (all unscored)
    assert "5.00" in txt                  # cluster 2 mean
    assert "\tNone\t" in txt              # unscored models written as None


def test_sitecustomize_patches_write_clustfcc_file_in_init_namespace(monkeypatch):
    """HaddockModule._run calls the name bound in clustfcc/__init__'s own
    from-import, so the replacement must be installed in BOTH the
    submodule and the package namespace."""

    _, _, clustfcc = _install_fake_haddock(monkeypatch)
    clustfcc_pkg = sys.modules["haddock.modules.analysis.clustfcc"]
    assert clustfcc.write_clustfcc_file.__module__ == "sitecustomize"
    assert clustfcc_pkg.write_clustfcc_file.__module__ == "sitecustomize"
    assert clustfcc_pkg.write_clustfcc_file is clustfcc.write_clustfcc_file


def test_sitecustomize_patches_before_clustfcc_import(monkeypatch):
    """Regression: the real clustfcc/__init__.py binds ``rank_clusters`` via
    from-import *at import time*, so the libclust patch must be in place
    before _patch_haddock triggers the first clustfcc import. A finder
    simulates that import-time binding."""
    sitecustomize = _load_repo_sitecustomize()

    haddock = types.ModuleType("haddock")
    libs = types.ModuleType("haddock.libs")
    libclust = types.ModuleType("haddock.libs.libclust")
    libontology = types.ModuleType("haddock.libs.libontology")
    modules = types.ModuleType("haddock.modules")
    analysis = types.ModuleType("haddock.modules.analysis")
    # Parent packages need __path__ for the import machinery to resolve
    # submodules through them.
    for pkg in (haddock, libs, modules, analysis):
        pkg.__path__ = []

    class _Log:
        def info(self, msg):
            pass

        def warning(self, msg):
            pass

    libclust.log = _Log()
    libontology.PDBFile = _fake_pdbfile_class()

    def orig_rank_clusters(clt_dic, threshold):
        raise AssertionError("original rank_clusters was called")

    libclust.rank_clusters = orig_rank_clusters
    libclust.write_structure_list = lambda *a, **k: None

    # NOTE: the clustfcc package is deliberately NOT pre-installed; the
    # finder below creates it when _patch_haddock imports it.
    for name, mod in {
        "haddock": haddock,
        "haddock.libs": libs,
        "haddock.libs.libclust": libclust,
        "haddock.libs.libontology": libontology,
        "haddock.modules": modules,
        "haddock.modules.analysis": analysis,
    }.items():
        monkeypatch.setitem(sys.modules, name, mod)

    class _Loader:
        def create_module(self, spec):
            return None

        def exec_module(self, module):
            # Import-time binding, as in the real clustfcc/__init__.py:
            from haddock.libs.libclust import (
                rank_clusters,
                write_structure_list,
            )
            module.rank_clusters = rank_clusters
            module.write_structure_list = write_structure_list
            sub = types.ModuleType(module.__name__ + ".clustfcc")
            sub.log = _Log()
            sub.write_clustfcc_file = lambda *a, **k: None
            module.clustfcc = sub
            sys.modules[sub.__name__] = sub

    class _Finder:
        def find_spec(self, fullname, path=None, target=None):
            if fullname == "haddock.modules.analysis.clustfcc":
                return importlib.machinery.ModuleSpec(fullname, _Loader())
            return None

    monkeypatch.setattr(
        sys, "meta_path", [_Finder()] + list(sys.meta_path))

    # The import system (and the loader) create these sys.modules entries
    # outside monkeypatch's tracking — remove them again (even on failure).
    try:
        sitecustomize._patch_haddock()

        import haddock.modules.analysis.clustfcc as cf
        assert cf.rank_clusters is not orig_rank_clusters
        assert cf.rank_clusters.__module__ == "sitecustomize"
        assert cf.write_structure_list.__module__ == "sitecustomize"
        assert cf.write_clustfcc_file.__module__ == "sitecustomize"
    finally:
        sys.modules.pop("haddock.modules.analysis.clustfcc.clustfcc", None)
        sys.modules.pop("haddock.modules.analysis.clustfcc", None)
