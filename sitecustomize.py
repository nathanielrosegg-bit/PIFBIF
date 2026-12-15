"""PIFBIF sitecustomize — defensive monkey-patches for third-party tools.

Python auto-imports ``sitecustomize`` at interpreter startup when it is
importable from ``sys.path``. The PIFBIF adapter puts the repo root on
``PYTHONPATH`` for every subprocess it launches (``pifbif/adapter.py``), so
this file is loaded by the HADDOCK3 wrapper *and* by the ``haddock3`` CLI
process the wrapper spawns — on every worker, with no per-env patching.

Currently patched (all None-score handling in the HADDOCK3 clustfcc path):

* ``haddock.libs.libclust.rank_clusters`` — a bare ``sort``/``sum`` over a
  list mixing ``None`` and floats is a ``TypeError``. Unscored models are
  excluded from the cluster average; a cluster with no scored models at all
  is ranked last (worst, ``inf``) instead of crashing the run.

* ``haddock.libs.libclust.write_structure_list`` — same ``None``-score
  problem in the model ranking output (sort key + ``f"{score:.2f}"``).
  Unscored models sort to the bottom and are written as ``None``.

* ``haddock.libs.libontology.PDBFile.__lt__`` / ``__gt__`` — the original
  comparisons (``self.score < other.score``) crash when either score is
  ``None``; this hits e.g. ``add_cluster_info``'s ``clt_dic[...].sort()``.
  Unscored models compare as worst (sort last).

* ``haddock.modules.analysis.clustfcc.clustfcc.write_clustfcc_file`` —
  sorts ``(score, PDBFile)`` tuples (crash on ``None``), ``np.mean`` over
  ``None`` (crash), and ``f"{score:.2f}"`` on ``None`` (crash). Unscored
  models sort last, are written as ``None``, and are excluded from the
  per-cluster mean (``no scored models`` when a cluster has none). The
  replacement is installed in BOTH the ``clustfcc`` submodule and the
  ``clustfcc/__init__`` module namespace, because ``HaddockModule._run``
  calls the name bound by ``__init__``'s own from-import.

Ordering matters: ``clustfcc/__init__.py`` binds ``rank_clusters`` and
friends via from-imports *at import time*, so the ``libclust`` patches must
be in place before ``clustfcc`` is first imported (which this function
triggers when patching ``write_clustfcc_file``). Patching ``libclust``
afterwards would leave ``clustfcc``'s bound names pointing at the original
functions.

The patches are idempotent (``_pifbif_patched`` marker) and a no-op when the
``haddock`` package is not installed in the current environment (e.g. the
``pifbif`` env running the orchestrator itself).

Note: with these patches, an all-unscored run (a pair that forms no
complex) *completes* instead of crashing. The HADDOCK3 wrapper therefore
checks the prodigyprotein scores on its success path and still reports
"no intermolecular contacts" as a failure, so the orchestrator records the
same error as before.
"""

import os


def _none_safe_key(model):
    """Sort key ranking unscored models (``score is None``) last."""
    return (model.score is None,
            model.score if model.score is not None else 0.0)


def _patch_haddock() -> None:
    try:
        from haddock.libs import libclust
    except Exception:
        return  # haddock3 not installed in this environment

    if getattr(libclust, "_pifbif_patched", False):
        return

    # ------------------------------------------------------------------
    # 1. libclust.rank_clusters
    # ------------------------------------------------------------------
    def rank_clusters(clt_dic, threshold):
        """None-safe replacement for ``haddock.libs.libclust.rank_clusters``.

        Models without a ProDIGY score (``score=None`` — no intermolecular
        contacts) are excluded from the cluster average; a cluster with no
        scored models at all is ranked last (worst) instead of crashing the
        run with ``TypeError``.
        """
        score_dic = {}
        for clt_id in clt_dic:
            scores = sorted(p.score for p in clt_dic[clt_id]
                            if p.score is not None)
            if not scores:
                score_dic[clt_id] = float("inf")
                continue
            denom = float(min(threshold, len(scores)))
            score_dic[clt_id] = sum(scores[:threshold]) / denom
        sorted_score_dic = sorted(score_dic.items(), key=lambda k: k[1])
        return score_dic, sorted_score_dic

    # ------------------------------------------------------------------
    # 2. libclust.write_structure_list
    # ------------------------------------------------------------------
    def write_structure_list(input_models, clustered_models, out_fname):
        """None-safe replacement for
        ``haddock.libs.libclust.write_structure_list`` (unscored models sort
        to the bottom and are written as ``None``)."""
        from pathlib import Path
        output_fname = Path(out_fname)
        output_str = f"rank\tmodel_name\tscore\tcluster_id{os.linesep}"
        structure_list = []
        for model in input_models:
            if model not in clustered_models:
                model.clt_id = "-"
                structure_list.append(model)
        structure_list.extend(clustered_models)
        structure_list.sort(key=_none_safe_key)
        for mdl_rank, mdl in enumerate(structure_list, start=1):
            score_str = f"{mdl.score:.2f}" if mdl.score is not None else "None"
            output_str += (
                f"{mdl_rank}\t{mdl.file_name}\t{score_str}\t{mdl.clt_id}"
                f"{os.linesep}")
        output_str += os.linesep
        libclust.log.info(f"Saving structure list to {output_fname}")
        with open(output_fname, "w") as out_fh:
            out_fh.write(output_str)

    # ------------------------------------------------------------------
    # 3. libontology.PDBFile.__lt__ / __gt__
    # ------------------------------------------------------------------
    from haddock.libs import libontology

    def pdb_lt(self, other):
        if self.score is None:
            return False  # unscored sorts last
        if other.score is None:
            return True
        return self.score < other.score

    def pdb_gt(self, other):
        if self.score is None:
            return False
        if other.score is None:
            return True
        return self.score > other.score

    # ------------------------------------------------------------------
    # Apply the libclust + PDBFile patches FIRST.
    #
    # clustfcc/__init__.py does `from haddock.libs.libclust import
    # rank_clusters, ...` and binds those function objects at import time.
    # Importing clustfcc (step 4 below) therefore has to happen AFTER the
    # patches are in place, or clustfcc keeps calling the originals.
    # ------------------------------------------------------------------
    libclust.rank_clusters = rank_clusters
    libclust.write_structure_list = write_structure_list
    libclust._pifbif_patched = True
    libontology.PDBFile.__lt__ = pdb_lt
    libontology.PDBFile.__gt__ = pdb_gt

    # ------------------------------------------------------------------
    # 4. clustfcc.write_clustfcc_file
    # ------------------------------------------------------------------
    try:
        import haddock.modules.analysis.clustfcc as _clustfcc_init
        import numpy as np
        from haddock.modules.analysis.clustfcc import clustfcc as _clustfcc

        def write_clustfcc_file(clusters, clt_centers, clt_dic, params,
                                sorted_score_dic,
                                output_fname="clustfcc.txt"):
            """None-safe replacement for
            ``haddock.modules.analysis.clustfcc.clustfcc.write_clustfcc_file``
            (unscored models sort last, are written as ``None``, and are
            excluded from the per-cluster mean)."""
            output_str = f"### clustfcc output ###{os.linesep}"
            output_str += os.linesep
            output_str += f"Clustering parameters {os.linesep}"
            output_str += (
                f"> contact_distance_cutoff={params['contact_distance_cutoff']}A"
                f"{os.linesep}"
            )
            output_str += f"> clust_cutoff={params['clust_cutoff']}" f"{os.linesep}"
            output_str += f"> min_population={params['min_population']}{os.linesep}"
            output_str += f"> strictness={params['strictness']}{os.linesep}"
            output_str += os.linesep
            output_str += (
                "Note: Models marked with * represent the center of the cluster"
                f"{os.linesep}"
            )
            output_str += f"-----------------------------------------------{os.linesep}"
            output_str += os.linesep
            output_str += f"Total # of clusters: {len(clusters)}{os.linesep}"
            for cluster_rank, _e in enumerate(sorted_score_dic, start=1):
                cluster_id, _ = _e
                center_pdb = clt_centers[cluster_id]
                model_score_l = sorted(clt_dic[cluster_id], key=_none_safe_key)
                subset_score_l = [
                    m.score for m in model_score_l if m.score is not None
                ][: params["min_population"]]
                if subset_score_l:
                    top_mean_score = np.mean(subset_score_l)
                    top_std = np.std(subset_score_l)
                    mean_str = f"{top_mean_score:.2f} +-{top_std:.2f}"
                else:
                    mean_str = "no scored models"
                output_str += (
                    f"{os.linesep}"
                    "-----------------------------------------------"
                    f"{os.linesep}"
                    f"Cluster {cluster_rank} (#{cluster_id}, "
                    f"n={len(model_score_l)}, "
                    f"top{params['min_population']}_avg_score = {mean_str})"
                    f"{os.linesep}"
                )
                output_str += os.linesep
                output_str += f"clt_rank\tmodel_name\tscore{os.linesep}"
                for model_ranking, pdb in enumerate(model_score_l, start=1):
                    score_str = (
                        f"{pdb.score:.2f}" if pdb.score is not None else "None"
                    )
                    if pdb.file_name == center_pdb.file_name:
                        output_str += (
                            f"{model_ranking}\t{pdb.file_name}\t{score_str}\t*"
                            f"{os.linesep}"
                        )
                    else:
                        output_str += (
                            f"{model_ranking}\t{pdb.file_name}\t{score_str}"
                            f"{os.linesep}"
                        )
            output_str += "-----------------------------------------------" f"{os.linesep}"
            _clustfcc.log.info("Saving detailed output to clustfcc.txt")
            with open(output_fname, "w") as out_fh:
                out_fh.write(output_str)

        # Patch BOTH namespaces: the submodule attribute and the name bound
        # in clustfcc/__init__ (which is what HaddockModule._run calls).
        _clustfcc.write_clustfcc_file = write_clustfcc_file
        _clustfcc_init.write_clustfcc_file = write_clustfcc_file
    except Exception:
        pass  # clustfcc module not importable; the other patches still apply


_patch_haddock()
