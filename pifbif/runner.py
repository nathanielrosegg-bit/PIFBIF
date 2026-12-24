"""Plugin runner: in-process execution or conda-env subprocess execution.

External plugins run through one of two contracts:

* **adapter** (preferred) — when the plugin dir has an ``adapter.yaml``,
  ``pifbif.adapter.run_step`` drives the run (settings stack, argv template,
  I/O capture to ``io.json``).
* **legacy** — otherwise the plugin's ``plugin.yaml`` ``command`` is launched
  as::

    conda run -n <env> <command> --record <record.json> --workdir <dir> --out <result.json>

  with ``PYTHONPATH`` pointed at the PIFBIF repo root so wrapper modules
  (``pifbif.plugins.<name>.cli``) are importable inside the target env.

Provenance (exact command, env fingerprint, duration, status, error) is
recorded on the record for every run.
"""

from __future__ import annotations

import json
import logging
import os
import shutil
import subprocess
import time
from datetime import UTC, datetime
from pathlib import Path

from pifbif import adapter
from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord, ProvenanceEntry
from pifbif.plugins.base import BasePlugin, PluginContext, PluginRequirements, PluginResult

log = logging.getLogger("pifbif.runner")

# Timeout for external plugin subprocesses; 0 = no timeout (heavy jobs can be long).
# (defined once in pifbif/adapter.py)
PLUGIN_TIMEOUT_ENV = adapter.PLUGIN_TIMEOUT_ENV


# ---------------------------------------------------------------------------
# Hardware / environment probes
# ---------------------------------------------------------------------------

def gpu_available(vendor: str | None = None) -> tuple[bool, str]:
    """Probe for a usable GPU. Returns (available, description)."""
    nvidia = shutil.which("nvidia-smi")
    rocm = shutil.which("rocm-smi")
    if vendor == "nvidia" and not nvidia:
        return False, "nvidia-smi not found"
    if vendor == "amd" and not rocm:
        return False, "rocm-smi not found"
    if nvidia:
        try:
            out = subprocess.run(
                ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
                capture_output=True, text=True, timeout=15, check=True,
            ).stdout.strip()
            return True, f"nvidia: {out.splitlines()[0]}"
        except (subprocess.SubprocessError, OSError):
            pass
    if rocm:
        try:
            out = subprocess.run(
                ["rocm-smi", "--showproductname"],
                capture_output=True, text=True, timeout=15, check=True,
            ).stdout
            for line in out.splitlines():
                if "Card Series" in line:
                    return True, f"amd: {line.split(':', 1)[1].strip()}"
            return True, "amd: rocm-smi present"
        except (subprocess.SubprocessError, OSError):
            pass
    return False, "no GPU tooling found"


def free_disk_gb(path: Path) -> float:
    usage = shutil.disk_usage(path)
    return usage.free / (1024**3)


# Per-process cache for conda_env_exists: {env_name: (exists, monotonic_ts)}.
_ENV_EXISTS_CACHE: dict[str, tuple[bool, float]] = {}
_ENV_EXISTS_TTL = 300.0


def conda_env_exists(env_name: str) -> bool:
    """Whether a conda env exists (cached per process for 5 minutes).

    ``conda env list`` output is the reliable source (the envs live under
    the user's miniforge3 on shared Lustre, not in a fixed home path). The
    directory fallbacks only cover a missing conda binary.
    """
    now = time.monotonic()
    hit = _ENV_EXISTS_CACHE.get(env_name)
    if hit is not None and now - hit[1] < _ENV_EXISTS_TTL:
        return hit[0]
    ok = False
    try:
        out = subprocess.run(
            ["conda", "env", "list"], capture_output=True, text=True, timeout=60, check=True
        ).stdout
        for line in out.splitlines():
            if line.strip().startswith(env_name + " "):
                ok = True
                break
    except (subprocess.SubprocessError, OSError, FileNotFoundError):
        pass
    if not ok:
        home = Path.home()
        ok = (home / ".conda" / "envs" / env_name).is_dir() or (
            home / "miniconda3" / "envs" / env_name
        ).is_dir() or (home / "miniforge3" / "envs" / env_name).is_dir()
    _ENV_EXISTS_CACHE[env_name] = (ok, now)
    return ok


def invalidate_env_cache(env_name: str | None = None) -> None:
    """Drop cached ``conda_env_exists`` results (call after env create/remove).

    ``None`` clears the whole cache; otherwise only ``env_name``'s entry.
    """
    if env_name is None:
        _ENV_EXISTS_CACHE.clear()
    else:
        _ENV_EXISTS_CACHE.pop(env_name, None)


def ensure_run_env(
    plugin: BasePlugin,
    env: str,
    config: Config,
    log_: logging.Logger,
    auto_create: bool | None = None,
) -> str | None:
    """Make sure an external plugin's conda env exists before a run.

    Returns ``None`` when the env is present or was auto-created, else the
    reason the run must be skipped (``PluginRunner.preflight``) or failed
    (pipeline external steps).

    Auto-create (P2) provisions the env from the plugin's install spec via
    ``install.ensure_plugin_env`` — env only: no source clones, no archive
    downloads, no install marker (specs that need those are rejected with a
    ``pifbif plugins install`` pointer). Command output is captured to
    ``cache/logs/<plugin>-autoenv-<ts>.log``.

    ``auto_create``: explicit per-invocation choice (the CLI
    ``--no-auto-create-env`` flag); ``None`` defers to the config
    (``plugins.<name>.auto_create_envs`` > top-level ``auto_create_envs`` >
    default on).
    """
    if conda_env_exists(env):
        return None
    if auto_create is None:
        auto_create = config.auto_create_envs(plugin.name)
    if not auto_create:
        return f"conda env '{env}' not found"
    try:
        from pifbif.plugins.install import ensure_plugin_env
    except Exception as exc:  # pragma: no cover - defensive import
        return f"conda env '{env}' not found (auto-create unavailable: {exc})"
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    log_path = config.cache_dir / "logs" / f"{plugin.name}-autoenv-{stamp}.log"
    log_.info(
        "auto-creating conda env '%s' for plugin '%s' (may take several "
        "minutes; log: %s)", env, plugin.name, log_path,
    )
    try:
        ok, notes = ensure_plugin_env(plugin, env, log_path=log_path)
    except Exception as exc:  # noqa: BLE001 - auto-create must never be fatal
        ok, notes = False, [f"auto-create error: {exc}"]
    # The env may exist now (success) or partially (failure): drop any stale
    # cached probe so later checks see reality.
    invalidate_env_cache(env)
    if ok:
        log_.info("conda env '%s' ready (plugin '%s')", env, plugin.name)
        return None
    detail = next(
        (n for n in reversed(notes) if "failed" in n or "needs" in n),
        notes[-1] if notes else "unknown error",
    )
    return f"conda env '{env}' not found (auto-create failed: {detail})"


# ---------------------------------------------------------------------------
# Runner
# ---------------------------------------------------------------------------

class PluginRunner:
    def __init__(
        self, config: Config, http: HttpClient, log_: logging.Logger | None = None,
        auto_create_env: bool | None = None,
    ):
        self.config = config
        self.http = http
        self.log = log_ or log
        # Per-invocation auto-create override (CLI --auto-create-env /
        # --no-auto-create-env). None -> the config decides
        # (Config.auto_create_envs); default on.
        self.auto_create_env = auto_create_env

    # -- preflight -------------------------------------------------------------

    def env_name(self, plugin: BasePlugin) -> str:
        """Effective conda env for a plugin.

        A per-machine ``plugins.<name>.conda_env`` override from
        ``PIFBIF_ROOT/.pifbif.yaml`` wins over the manifest's canonical env
        (env names differ across machines, e.g. ``BOLTZ2`` vs ``boltz2``).
        """
        return self.config.conda_env_override(plugin.name) or plugin.conda_env

    def preflight(self, plugin: BasePlugin, ctx: PluginContext) -> str | None:
        """Return a skip reason if the plugin cannot run, else None."""
        if not plugin.enabled(ctx):
            return "disabled by config"
        if plugin.requires_gpu:
            ok, desc = gpu_available((plugin.requires or PluginRequirements()).gpu)
            if not ok:
                return f"GPU unavailable ({desc})"
        if plugin.min_storage_gb > 0:
            free = free_disk_gb(ctx.cache_dir.parent)
            if free < plugin.min_storage_gb:
                return f"insufficient disk ({free:.1f} GB free < {plugin.min_storage_gb} GB)"
        if plugin.is_external:
            # GPU/disk gates ran above: never provision an env on a machine
            # that cannot run the tool. Auto-create is env-only (see
            # ensure_run_env); a skip reason means the run cannot proceed.
            reason = ensure_run_env(
                plugin, self.env_name(plugin), self.config, self.log,
                auto_create=self.auto_create_env,
            )
            if reason is not None:
                return reason
        return None

    # -- execution ---------------------------------------------------------------

    def run(self, plugin: BasePlugin, record: ProteinRecord, ctx: PluginContext,
            source: str | None = None) -> PluginResult:
        """Run a plugin. ``source`` overrides the provenance source name
        (pipelines pass the step alias so a plugin may appear twice)."""
        start = time.monotonic()
        skip_reason = self.preflight(plugin, ctx)
        if skip_reason:
            result = PluginResult(status="skipped", error=skip_reason, duration=time.monotonic() - start)
        elif plugin.is_external:
            result = self._run_external(plugin, record, ctx, start)
        else:
            result = self._run_inprocess(plugin, record, ctx, start)
        self._record_provenance(plugin, record, result, source=source)
        return result

    def _run_inprocess(
        self, plugin: BasePlugin, record: ProteinRecord, ctx: PluginContext, start: float
    ) -> PluginResult:
        try:
            result = plugin.run(record, ctx)
            result.duration = time.monotonic() - start
            return result
        except Exception as exc:
            return PluginResult(
                status="error", error=f"{type(exc).__name__}: {exc}", duration=time.monotonic() - start
            )

    def _run_external(
        self, plugin: BasePlugin, record: ProteinRecord, ctx: PluginContext, start: float
    ) -> PluginResult:
        workdir = ctx.workdir() / plugin.name
        workdir.mkdir(parents=True, exist_ok=True)
        adapter_cfg = (
            adapter.load_adapter_config(plugin.plugin_dir)
            if plugin.plugin_dir is not None
            else None
        )
        if adapter_cfg is not None:
            return self._run_external_adapter(plugin, record, ctx, workdir)
        # Legacy contract (no adapter.yaml): --record/--workdir/--out.
        record_path = workdir / "record.json"
        record_path.write_text(record.to_json())
        out_path = workdir / "result.json"
        if out_path.exists():
            out_path.unlink()

        env = os.environ.copy()
        repo_root = str(self.config.paths.root)
        env["PYTHONPATH"] = repo_root + os.pathsep + env.get("PYTHONPATH", "")
        env["PIFBIF_ROOT"] = repo_root

        cmd = [
            "conda", "run", "--no-capture-output", "-n", self.env_name(plugin),
            *plugin.command.split(),
            "--record", str(record_path),
            "--workdir", str(workdir),
            "--out", str(out_path),
        ]
        timeout = float(os.environ.get(PLUGIN_TIMEOUT_ENV, "0") or 0) or None
        self.log.info("running external plugin %s: %s", plugin.name, " ".join(cmd))
        try:
            proc = subprocess.run(
                cmd, capture_output=True, text=True, timeout=timeout, env=env
            )
        except subprocess.TimeoutExpired:
            return PluginResult(
                status="error",
                error=f"timeout after {timeout}s",
                duration=time.monotonic() - start,
            )
        except (OSError, FileNotFoundError) as exc:
            return PluginResult(
                status="error", error=str(exc), duration=time.monotonic() - start
            )

        if proc.returncode != 0:
            tail = (proc.stderr or proc.stdout or "")[-2000:]
            return PluginResult(
                status="error",
                error=f"exit {proc.returncode}: {tail}",
                duration=time.monotonic() - start,
            )
        if not out_path.exists():
            return PluginResult(
                status="error",
                error="plugin did not write result.json",
                duration=time.monotonic() - start,
            )
        try:
            payload = json.loads(out_path.read_text())
        except (json.JSONDecodeError, OSError) as exc:
            return PluginResult(
                status="error",
                error=f"bad result.json: {exc}",
                duration=time.monotonic() - start,
            )
        return PluginResult(
            status=payload.get("status", "ok"),
            data=payload.get("data"),
            artifacts=payload.get("artifacts", []),
            raw=payload.get("raw"),
            duration=time.monotonic() - start,
            error=payload.get("error"),
        )

    def _run_external_adapter(
        self, plugin: BasePlugin, record: ProteinRecord, ctx: PluginContext, workdir: Path
    ) -> PluginResult:
        """Adapter-based external run (``adapter.yaml`` present)."""
        io = adapter.run_step(
            plugin, record, self.config, workdir,
            settings=ctx.settings,
            user_settings=self.config.user_plugin_settings(plugin.name),
            overrides=ctx.overrides,
            context=f"plugin-{plugin.name}",
        )
        return PluginResult(
            status=io["status"],
            artifacts=list(io.get("outputs", {}).values()),
            duration=io.get("duration", 0.0),
            error=io.get("error"),
            command=io.get("command"),
            env_fingerprint=io.get("env_fingerprint"),
        )

    # -- provenance ---------------------------------------------------------------

    def _record_provenance(
        self, plugin: BasePlugin, record: ProteinRecord, result: PluginResult,
        source: str | None = None,
    ) -> None:
        entry = ProvenanceEntry(
            source=source or plugin.name,
            status=result.status,
            version=plugin.version,
            fetched_at=HttpClient.now(),
            duration=round(result.duration, 3),
            error=result.error,
        )
        if plugin.is_external:
            entry.command = result.command or (
                f"conda run -n {plugin.conda_env} {plugin.command}"
            )
            entry.env_fingerprint = result.env_fingerprint or adapter.env_fingerprint(
                plugin.conda_env
            )
        record.add_provenance(entry)
