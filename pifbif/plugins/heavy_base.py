"""Shared base for the heavy in-process orchestrator plugins.

``ppi_chain``, ``benchmark_chain`` and ``effector_scanner`` all orchestrate
the same heavy stages — BOLTZ2 monomer / dimer prediction, PPLM-Contact,
HADDOCK3 through the universal adapter — and differ only in how they batch
the work (all×all pairs, benchmark entries, effector×genome pairs). This
base holds the stage helpers so the stage logic (commands, env, MSA cache
wiring, reuse markers, recompute-on-change) lives in one place.

Subclasses set ``name`` (used as the log prefix and the HADDOCK3 adapter
context, ``<name>-haddock3``) and implement ``run``.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

from pifbif import adapter, msa_cache, msa_precompute, reuse
from pifbif.plugins import default_registry
from pifbif.plugins.base import BasePlugin, PluginContext

# pifbif/plugins/ (this module's directory)
PLUGINS_ROOT = Path(__file__).resolve().parent
PPLM_ROOT = PLUGINS_ROOT / "pplm" / "source" / "PPLM"

# haddock3 adapter settings forwarded from ctx.settings
_H3_KEYS = (
    "ncores", "sampling", "nemsteps", "kncs", "seed",
    "top_clusters", "top_models", "contact_prob_cutoff", "max_restraints",
)


class HeavyChainBase(BasePlugin):
    """Shared stage helpers for the heavy orchestrator plugins.

    ``name`` (set by each subclass) is used as the log prefix and as the
    HADDOCK3 adapter context. Subclasses implement ``run`` and may add
    stage-specific helpers (e.g. ``_split_dimer`` in ppi_chain).
    """

    # ------------------------------------------------------------------
    # helpers
    # ------------------------------------------------------------------

    def _env(self, ctx: PluginContext, name: str, default: str) -> str:
        """Effective conda env (per-machine .pifbif.yaml override wins)."""
        return ctx.config.conda_env_override(name) or default

    @staticmethod
    def _pick_gpu(settings: dict, key: str = "boltz_gpu") -> int:
        """GPU index for a GPU stage.

        ``settings[key]`` may be an explicit int / numeric string, or
        ``"auto"`` (default): the GPU with the most free memory per
        ``nvidia-smi``, falling back to 0 when detection is not possible.
        """
        gpu = settings.get(key, "auto")
        if isinstance(gpu, int):
            return gpu
        if isinstance(gpu, str) and gpu.strip().isdigit():
            return int(gpu.strip())
        try:
            out = subprocess.run(
                ["nvidia-smi", "--query-gpu=index,memory.free",
                 "--format=csv,noheader,nounits"],
                capture_output=True, text=True, timeout=30,
            )
            if out.returncode == 0:
                best_idx, best_free = 0, -1
                for line in out.stdout.strip().splitlines():
                    parts = [p.strip() for p in line.split(",")]
                    if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
                        idx, free = int(parts[0]), int(parts[1])
                        if free > best_free:
                            best_idx, best_free = idx, free
                return best_idx
        except Exception:
            pass
        return 0

    def _run_cmd(self, ctx: PluginContext, cmd: list[str], label: str,
                 env: dict | None = None,
                 log_path: Path | None = None,
                 timeout: float | None = None) -> subprocess.CompletedProcess:
        """Run a subprocess; optionally tee its output to ``log_path``.

        ``timeout`` (seconds, 0/None = no timeout) bounds the run so a stuck
        subprocess (e.g. the PPI scan) fails the stage instead of hanging the
        whole batch forever.
        """
        ctx.log.info("%s [%s]: %s", self.name, label, " ".join(cmd))
        proc = subprocess.run(cmd, capture_output=True, text=True, env=env,
                              timeout=timeout or None)
        if log_path is not None:
            log_path.parent.mkdir(parents=True, exist_ok=True)
            with log_path.open("w") as f:
                f.write(f"command: {' '.join(cmd)}\n")
                f.write(f"exit: {proc.returncode}\n")
                f.write("=== stdout ===\n")
                f.write(proc.stdout or "")
                f.write("\n=== stderr ===\n")
                f.write(proc.stderr or "")
        if proc.returncode != 0:
            tail = (proc.stderr or proc.stdout or "")[-2000:]
            raise RuntimeError(f"{label} failed (exit {proc.returncode}): {tail}")
        return proc

    def _msa_for(self, ctx: PluginContext, seq: str, settings: dict) -> Path | None:
        """Cached HHblits a3m for ``seq`` (1.5), or None.

        The key matches the MSA precompute's (msa_cache): md5 of the
        sequence + the sorted DB release name(s), so a protein searched by
        the precompute is found here without re-running HHblits.
        """
        if not msa_cache.enabled(settings):
            return None
        db_prefixes = msa_precompute.msa_db_prefixes(settings)
        return msa_cache.cached_msa(ctx.cache_dir,
                                    msa_cache.msa_key(seq, db_prefixes))

    def _boltz_prepare(self, ctx: PluginContext, seq: str, out_dir: Path,
                       settings: dict, label: str,
                       invalidate: tuple[Path, ...] = ()) -> dict:
        """Reuse/recompute decision + protein.yaml (no subprocess).

        Returns ``{"mode": "reuse", "model": Path, "msa_source": str}`` when
        an existing complete model can be reused, else
        ``{"mode": "run", "msa_source": str, "recomputed": bool}`` with
        ``out_dir/protein.yaml`` written and (on recompute) the stale work
        dirs removed.

        The MSA source is "cache" when a cached HHblits a3m exists for this
        sequence (1.5), else "empty". A model previously built with an
        empty MSA is recomputed once a cached MSA becomes available
        (``recomputed`` is True then); the caller passes downstream work
        dirs to remove in ``invalidate`` (their artifacts would be derived
        from the stale model).
        """
        out_dir.mkdir(parents=True, exist_ok=True)
        msa_path = self._msa_for(ctx, seq, settings)
        msa_source = "cache" if msa_path is not None else "empty"
        recomputed = False
        # Reuse an existing top model so re-runs of a batch are idempotent
        # (skips ~10 min of GPU work per monomer and keeps the contact
        # stage's artifacts consistent with the PDB they were derived from).
        existing = sorted(out_dir.glob("*/predictions/*/*_model_0.pdb"))
        if existing and reuse.is_complete(out_dir):
            prev_source = None
            src_file = out_dir / "msa_source.json"
            if src_file.exists():
                try:
                    prev_source = json.loads(src_file.read_text()).get("msa")
                except (json.JSONDecodeError, OSError):
                    prev_source = None
            # Pre-1.5 models (no marker) were all built with msa: empty.
            if prev_source in (None, "empty") and msa_source == "cache":
                ctx.log.info(
                    "%s [%s]: cached MSA now available; "
                    "recomputing the model (was msa: empty)", self.name, label)
                for d in invalidate:
                    shutil.rmtree(d, ignore_errors=True)
                shutil.rmtree(out_dir)
                out_dir.mkdir(parents=True)
                recomputed = True
            else:
                ctx.log.info("%s [%s]: reusing existing model PDB %s",
                             self.name, label, existing[0])
                return {"mode": "reuse", "model": existing[0],
                        "msa_source": prev_source or "empty"}
        yaml_path = out_dir / "protein.yaml"
        # msa: <a3m path> when a cached MSA exists (1.5); else msa: empty
        # (run BOLTZ2 offline with no MSA — no MSA server / API key needed).
        msa_yaml = f"\"{msa_path}\"" if msa_path is not None else "empty"
        yaml_path.write_text(
            "version: 1\nsequences:\n"
            f"  - protein:\n      id: A\n      sequence: \"{seq}\"\n      msa: {msa_yaml}\n"
        )
        return {"mode": "run", "msa_source": msa_source,
                "recomputed": recomputed}

    def _boltz_finalize(self, ctx: PluginContext, out_dir: Path,
                        msa_source: str, label: str,
                        log_path: Path | None, io: dict) -> tuple[Path, str]:
        """Post-process a finished BOLTZ2 step (serial or fleet): locate the
        top model (io.json named output first, glob fallback), write the
        MSA-source marker + completion marker + stage log. Raises on
        failure."""
        self._write_stage_log(log_path, io)
        if io["status"] != "ok":
            raise RuntimeError(f"{label} failed: {io.get('error')}")
        # The worker-computed named output avoids a (possibly stale)
        # directory listing on the control node; the glob is the fallback.
        model = io.get("outputs", {}).get("predicted_structure")
        if not model:
            # boltz writes <out_dir>/boltz_results_<stem>/predictions/<stem>/<stem>_model_<rank>.pdb
            matches = sorted(out_dir.glob("*/predictions/*/*_model_0.pdb"))
            if not matches:
                raise RuntimeError(f"{label}: no *_model_0.pdb under {out_dir}")
            model = str(matches[0])
        model = Path(model)
        (out_dir / "msa_source.json").write_text(
            json.dumps({"msa": msa_source}))
        reuse.write_done(out_dir, [model])
        return model, msa_source

    def _boltz(self, ctx: PluginContext, seq: str, out_dir: Path,
               settings: dict, label: str, log_path: Path | None = None,
               invalidate: tuple[Path, ...] = ()) -> tuple[Path, str, bool]:
        """BOLTZ2 predict (one chain); return (top model PDB, MSA source,
        recomputed). Serial composition of ``_boltz_prepare`` +
        ``_boltz_finalize`` (the fleet path calls them separately)."""
        prep = self._boltz_prepare(ctx, seq, out_dir, settings, label,
                                   invalidate=invalidate)
        if prep["mode"] == "reuse":
            return prep["model"], prep["msa_source"], False
        # boltz --devices is a COUNT (not an index), so Lightning would always
        # take GPU 0; pin the GPU explicitly via CUDA_VISIBLE_DEVICES so a
        # busy GPU 0 cannot OOM the (larger) dimer run.
        gpu_id = self._pick_gpu(settings)
        ctx.log.info("%s [%s]: CUDA_VISIBLE_DEVICES=%s", self.name, label, gpu_id)
        io = self._run_boltz(
            ctx, out_dir,
            {"devices": settings["boltz_devices"],
             "recycling_steps": settings["recycling_steps"]},
            extra_env={"CUDA_VISIBLE_DEVICES": str(gpu_id)},
            context=f"{self.name}-boltz",
        )
        model, msa_source = self._boltz_finalize(
            ctx, out_dir, prep["msa_source"], label, log_path, io)
        return model, msa_source, prep["recomputed"]

    def _boltz_dimer_prepare(self, ctx: PluginContext, seq_a: str, seq_b: str,
                             out_dir: Path, settings: dict, label: str,
                             invalidate: tuple[Path, ...] = ()) -> dict:
        """Reuse/recompute decision + two-chain protein.yaml (no subprocess).

        Both chains must share the same msa value, so the dimer uses cached
        MSAs only when BOTH chains have them; otherwise both are empty.
        Recompute-on-cached-MSA works as in _boltz_prepare.
        """
        out_dir.mkdir(parents=True, exist_ok=True)
        msa_a = self._msa_for(ctx, seq_a, settings)
        msa_b = self._msa_for(ctx, seq_b, settings)
        msa_source = "cache" if (msa_a is not None and msa_b is not None) \
            else "empty"
        recomputed = False
        # Reuse an existing top model (idempotent re-runs, see _boltz).
        existing = sorted(out_dir.glob("*/predictions/*/*_model_0.pdb"))
        if existing and reuse.is_complete(out_dir):
            prev_source = None
            src_file = out_dir / "msa_source.json"
            if src_file.exists():
                try:
                    prev_source = json.loads(src_file.read_text()).get("msa")
                except (json.JSONDecodeError, OSError):
                    prev_source = None
            # Pre-1.5 models (no marker) were all built with msa: empty.
            if prev_source in (None, "empty") and msa_source == "cache":
                ctx.log.info(
                    "%s [%s]: cached MSAs now available; "
                    "recomputing the dimer (was msa: empty)", self.name, label)
                for d in invalidate:
                    shutil.rmtree(d, ignore_errors=True)
                shutil.rmtree(out_dir)
                out_dir.mkdir(parents=True)
                recomputed = True
            else:
                ctx.log.info("%s [%s]: reusing existing model PDB %s",
                             self.name, label, existing[0])
                return {"mode": "reuse", "model": existing[0],
                        "msa_source": prev_source or "empty"}
        yaml_path = out_dir / "protein.yaml"
        # Both chains share the same msa value (see above).
        msa_yaml_a = f"\"{msa_a}\"" if msa_source == "cache" else "empty"
        msa_yaml_b = f"\"{msa_b}\"" if msa_source == "cache" else "empty"
        yaml_path.write_text(
            "version: 1\nsequences:\n"
            f"  - protein:\n      id: A\n      sequence: \"{seq_a}\"\n      msa: {msa_yaml_a}\n"
            f"  - protein:\n      id: B\n      sequence: \"{seq_b}\"\n      msa: {msa_yaml_b}\n"
        )
        return {"mode": "run", "msa_source": msa_source,
                "recomputed": recomputed}

    def _boltz_dimer_finalize(self, ctx: PluginContext, out_dir: Path,
                              msa_source: str, label: str,
                              log_path: Path | None, io: dict) -> tuple[Path, str]:
        """Post-process a finished BOLTZ2 dimer step (serial or fleet);
        see ``_boltz_finalize``."""
        self._write_stage_log(log_path, io)
        if io["status"] != "ok":
            raise RuntimeError(f"{label} failed: {io.get('error')}")
        model = io.get("outputs", {}).get("predicted_structure")
        if not model:
            matches = sorted(out_dir.glob("*/predictions/*/*_model_0.pdb"))
            if not matches:
                raise RuntimeError(f"{label}: no *_model_0.pdb under {out_dir}")
            model = str(matches[0])
        model = Path(model)
        (out_dir / "msa_source.json").write_text(
            json.dumps({"msa": msa_source}))
        reuse.write_done(out_dir, [model])
        return model, msa_source

    def _boltz_dimer(self, ctx: PluginContext, seq_a: str, seq_b: str,
                     out_dir: Path, settings: dict, label: str,
                     log_path: Path | None = None,
                     invalidate: tuple[Path, ...] = ()) -> tuple[Path, str, bool]:
        """BOLTZ2 two-chain (dimer) prediction; return (top model PDB, MSA
        source, recomputed). Serial composition of
        ``_boltz_dimer_prepare`` + ``_boltz_dimer_finalize``."""
        prep = self._boltz_dimer_prepare(ctx, seq_a, seq_b, out_dir, settings,
                                         label, invalidate=invalidate)
        if prep["mode"] == "reuse":
            return prep["model"], prep["msa_source"], False
        gpu_id = self._pick_gpu(settings)
        ctx.log.info("%s [%s]: CUDA_VISIBLE_DEVICES=%s", self.name, label, gpu_id)
        io = self._run_boltz(
            ctx, out_dir,
            {"devices": settings["boltz_devices"],
             "recycling_steps": settings["recycling_steps"]},
            extra_env={"CUDA_VISIBLE_DEVICES": str(gpu_id)},
            context=f"{self.name}-boltz",
        )
        model, msa_source = self._boltz_dimer_finalize(
            ctx, out_dir, prep["msa_source"], label, log_path, io)
        return model, msa_source, prep["recomputed"]

    def _contact(self, ctx: PluginContext, mon_a: Path, mon_b: Path,
                 out_dir: Path, settings: dict,
                 log_path: Path | None = None) -> Path:
        """PPLM-Contact on two monomer PDBs; return the contact txt path.

        run_pplm-contact.py derives every workspace filename from the PDB
        *stem* (target1 = pdbA.stem, target2 = pdbB.stem). Both BOLTZ2
        monomer outputs are named ``protein_model_0.pdb`` (identical stems),
        so passing them directly would make target1 == target2: monomer B's
        MSA/features would silently overwrite monomer A's, and the "paired"
        MSA would pair B with itself (2xL columns instead of lenA+lenB).
        The adapter materializes the PDBs under the unique stems monA/monB.

        MSA cache: cached per-protein a3m files are staged into the
        workspace so PPLM skips the HHblits search (it already does when
        the .a3m exists); fresh MSAs are stored back afterwards.

        The binary runs through the universal adapter (2.2): the adapter
        materializes monA/monB and runs run_pplm-contact.py, capturing the
        io.json provenance and quarantining failures.
        """
        # The MSA-cache keys come from the monomer sequences (PPLM's exact
        # PDB→sequence extraction, so the key is what HHblits searches).
        seq_a = msa_cache.pdb_sequence(mon_a)
        seq_b = msa_cache.pdb_sequence(mon_b)
        prep = self._contact_prepare(ctx, seq_a, seq_b, out_dir, settings)
        # The contact stage is long (HHblits MSA search, ccmpred DCA,
        # ESM-MSA, PPLM attention) and idempotent: run_pplm-contact.py skips
        # any artifact that already exists, so a retry only redoes the
        # failed sub-step. One retry matters on a shared, overcommitted
        # node where ccmpred's multi-GB allocation can be transiently
        # rejected ("Not enough memory to allocate variables!").
        io: dict
        for attempt in (1, 2):
            io = self._run_contact(
                ctx, mon_a, mon_b, out_dir,
                {"n_cpu": settings["contact_n_cpu"], "gpu_id": prep["gpu_arg"]},
                prep["extra_env"],
                context=f"{self.name}-pplm_contact",
            )
            if io["status"] == "ok" or attempt == 2:
                break
            ctx.log.warning(
                "%s [pplm_contact]: attempt 1 failed (%s); retrying",
                self.name, io.get("error"),
            )
        return self._contact_finalize(ctx, out_dir, prep["msa_keys"],
                                      "pplm_contact", log_path, io)

    def _contact_prepare(self, ctx: PluginContext, seq_a: str, seq_b: str,
                         out_dir: Path, settings: dict) -> dict:
        """Device policy + MSA-cache staging (no subprocess).

        ``seq_a``/``seq_b`` are the monomer sequences (the MSA-cache keys
        are md5(sequence + UniRef30 release), so the PDBs themselves are
        not needed here). Returns ``{"gpu_arg": str, "extra_env": dict,
        "msa_keys": dict}``.
        """
        out_dir.mkdir(parents=True, exist_ok=True)
        # Device policy: "cpu" (default) runs the PPLM-Contact forward on
        # CPU — CUDA_VISIBLE_DEVICES="" makes torch.cuda.is_available()
        # False, so run_pplm-contact.py falls back to device="cpu"
        # (the --gpu_id value is then ignored). "auto" / int use a GPU
        # (auto = most free memory, same policy as BOLTZ2).
        gpu_setting = str(settings.get("contact_gpu_id", "cpu")).strip().lower()
        extra_env: dict[str, str] = {}
        if gpu_setting == "cpu":
            gpu_arg = "0"
            extra_env["CUDA_VISIBLE_DEVICES"] = ""
            ctx.log.info("%s [pplm_contact]: device cpu", self.name)
        else:
            gpu_arg = str(self._pick_gpu(settings, key="contact_gpu_id"))
            ctx.log.info("%s [pplm_contact]: CUDA device cuda:%s",
                         self.name, gpu_arg)
        # Optional local UniRef30 (e.g. a /dev/shm stage): PPLM's
        # pplm_contact/config.py reads PIFBIF_UNIREF30 with a Lustre fallback.
        uniref30 = settings.get("uniref30") or os.environ.get("PIFBIF_UNIREF30")
        if uniref30:
            extra_env["PIFBIF_UNIREF30"] = str(uniref30)
            ctx.log.info("%s [pplm_contact]: UniRef30 prefix %s",
                         self.name, uniref30)
        # MSA cache: stage cached a3m files into the workspace (the adapter
        # workdir) so PPLM skips the HHblits search (it already does when
        # the .a3m exists).
        msa_keys: dict[str, str] = {}
        if msa_cache.enabled(settings):
            db_prefixes = msa_precompute.msa_db_prefixes(settings)
            for stem, seq in (("monA", seq_a), ("monB", seq_b)):
                key = msa_cache.msa_key(seq, db_prefixes)
                msa_keys[stem] = key
                cached = msa_cache.cached_msa(ctx.cache_dir, key)
                if cached is not None:
                    shutil.copyfile(cached, out_dir / (stem + ".a3m"))
                    ctx.log.info(
                        "%s [pplm_contact]: MSA cache hit %s", self.name, key)
        return {"gpu_arg": gpu_arg, "extra_env": extra_env,
                "msa_keys": msa_keys}

    def _contact_finalize(self, ctx: PluginContext, out_dir: Path,
                          msa_keys: dict[str, str], label: str,
                          log_path: Path | None, io: dict) -> Path:
        """Post-process a finished PPLM-Contact step (serial or fleet):
        locate the contact txt (io.json named output first), store fresh
        MSAs back into the cache, write the completion marker + stage log.
        Raises on failure."""
        self._write_stage_log(log_path, io)
        if io["status"] != "ok":
            raise RuntimeError(f"{label} failed: {io.get('error')}")
        contact_txt = io.get("outputs", {}).get("contact_txt")
        if not contact_txt:
            contact_txt = str(out_dir / f"{out_dir.name}.pred_contact.txt")
        contact_txt = Path(contact_txt)
        if not contact_txt.exists():
            raise RuntimeError(f"pplm_contact: no contact txt at {contact_txt}")
        # Store fresh MSAs back into the shared per-protein cache.
        for stem, key in msa_keys.items():
            msa_file = out_dir / (stem + ".a3m")
            if msa_file.is_file() and msa_file.stat().st_size > 0:
                msa_cache.store_msa(ctx.cache_dir, key, msa_file)
                ctx.log.info("%s [pplm_contact]: MSA cached %s", self.name, key)
        reuse.write_done(out_dir, [contact_txt])
        return contact_txt

    # ------------------------------------------------------------------
    # adapter-routed stage runners (2.2)
    # ------------------------------------------------------------------

    def _run_boltz(self, ctx: PluginContext, out_dir: Path,
                   boltz_settings: dict, extra_env: dict,
                   context: str) -> dict:
        """Run ``boltz predict`` through the universal adapter.

        The orchestrator has already written ``out_dir/protein.yaml`` (MSA +
        chain logic); this config (no inputs / renders) only runs the binary
        and captures the io.json provenance / quarantines failures.
        """
        plugin = default_registry(ctx.config).get("boltz2")
        if plugin is None:
            raise RuntimeError("boltz2 plugin not found in registry")
        return adapter.run_step(
            plugin, ctx.record, ctx.config, out_dir,
            settings=boltz_settings,
            user_settings=ctx.config.user_plugin_settings("boltz2"),
            overrides=ctx.overrides,
            extra_env=extra_env,
            context=context,
            config_path=PLUGINS_ROOT / "boltz2" / "adapter_orchestrator.yaml",
        )

    def _run_contact(self, ctx: PluginContext, mon_a: Path, mon_b: Path,
                     out_dir: Path, contact_settings: dict, extra_env: dict,
                     context: str) -> dict:
        """Run run_pplm-contact.py through the universal adapter.

        The adapter materializes the monomer PDBs under the unique stems
        monA/monB (``input/``) and runs the script with the workdir as its
        output folder (the workspace).
        """
        plugin = default_registry(ctx.config).get("pplm")
        if plugin is None:
            raise RuntimeError("pplm plugin not found in registry")
        return adapter.run_step(
            plugin, ctx.record, ctx.config, out_dir,
            inputs={
                "script": str(PPLM_ROOT / "run_pplm-contact.py"),
                "monA": str(mon_a),
                "monB": str(mon_b),
            },
            settings=contact_settings,
            user_settings=ctx.config.user_plugin_settings("pplm"),
            overrides=ctx.overrides,
            extra_env=extra_env,
            context=context,
        )

    @staticmethod
    def _write_stage_log(log_path: Path | None, io: dict) -> None:
        """Tee the adapter io payload to a per-stage log file."""
        if log_path is None:
            return
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with log_path.open("w") as f:
            f.write(f"command: {io.get('command', '-')}\n")
            f.write(f"status: {io.get('status', '-')}\n")
            f.write(f"error: {io.get('error') or '-'}\n")

    @staticmethod
    def _stage_duration(workdir: Path) -> float | None:
        """Step duration (seconds) from ``workdir/io.json`` (None if absent)."""
        io_path = Path(workdir) / "io.json"
        if not io_path.exists():
            return None
        try:
            io = json.loads(io_path.read_text())
        except (json.JSONDecodeError, OSError):
            return None
        dur = io.get("duration")
        return float(dur) if isinstance(dur, (int, float)) else None

    def _haddock3(self, ctx: PluginContext, receptor: Path, ligand: Path,
                  restraints: Path | None, workdir: Path, settings: dict,
                  reference: Path | None = None,
                  restraints_tbl: Path | None = None) -> dict:
        """HADDOCK3 through the universal adapter; return the io.json payload.

        ``reference`` (a PDB) enables caprieval scoring; ``restraints_tbl``
        (a pre-made AIR TBL, e.g. a BM5 ambig.tbl) is used directly as
        ``ambig_fname`` (oracle) and takes precedence over ``restraints``.
        """
        plugin = default_registry(ctx.config).get("haddock3")
        if plugin is None:
            raise RuntimeError("haddock3 plugin not found in registry")
        h3_settings = {k: settings[k] for k in _H3_KEYS if k in settings}
        io = adapter.run_step(
            plugin, ctx.record, ctx.config, workdir,
            inputs={
                "receptor": str(receptor),
                "ligand": str(ligand),
                "restraints": str(restraints) if restraints else "",
                "reference": str(reference) if reference else "",
                "restraints_tbl": str(restraints_tbl) if restraints_tbl else "",
            },
            settings=h3_settings,
            user_settings=ctx.config.user_plugin_settings("haddock3"),
            overrides=ctx.overrides,
            context=f"{self.name}-haddock3",
        )
        if io["status"] != "ok":
            raise RuntimeError(f"haddock3 failed: {io.get('error')}")
        return io

    @staticmethod
    def _haddock3_run_dir(workdir: Path) -> Path:
        return workdir / "output" / "haddock3_run"

    @staticmethod
    def _top_models(run_dir: Path, n: int = 3,
                    model_files: list[Path] | None = None) -> list[Path]:
        """Top ranked HADDOCK3 models (cluster rank, then model rank).

        ``model_files`` (worker-computed, e.g. from io.json outputs) is
        preferred over globbing — a directory listing on a different
        machine can be stale (Lustre lazystatfs).
        """
        if model_files is None:
            if not run_dir.exists():
                return []
            model_files = sorted(run_dir.glob("*/cluster_*_model_*.pdb"))
        if not model_files:
            return []
        def key(p: Path):
            parts = p.name.replace(".pdb", "").split("_")
            # cluster_<clt_rank>_model_<clt_model_rank>
            try:
                return (int(parts[1]), int(parts[3]))
            except (IndexError, ValueError):
                return (10**9, 10**9)
        return sorted(model_files, key=key)[:n]

    def _copy_haddock3_log(self, workdir: Path, log_path: Path) -> None:
        """Copy the HADDOCK3 run ``log`` into the per-stage log dir."""
        src = self._haddock3_run_dir(workdir) / "log"
        if src.exists():
            log_path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, log_path)
