"""Pipeline runner: run a chain of plugins on a record, feeding data between steps.

This is the *generic chain runner* (``pifbif run <pipeline>``): it executes
user-defined plugin chains declared in ``pipelines/<name>.yaml``. It is NOT
the gather/data-acquisition flow — that is ``pifbif/pipeline.py`` (singular
``pipeline`` = the one fixed gather flow; plural ``pipelines`` = this
runner for user-defined chains).

Pipeline definitions live in ``pipelines/<name>.yaml`` (one file per pipeline,
hand-editable)::

    name: pipeline1
    description: BOLTZ2 monomer -> HADDOCK3 refinement
    steps:
      - plugin: boltz2
        settings: {devices: cuda, recycling_steps: 3}
        inputs: {sequence: record.sequence.seq}
      - plugin: haddock3
        inputs:
          receptor: boltz2.outputs.predicted_structure
          ligand: record.accessions.pdb[0]

Reference syntax for input / setting values (see
``pifbif.adapter.resolve_ref``):

* ``record.<dotted.path>``   a field of the record (``[N]`` index ok)
* ``<step>.outputs.<name>``  a named output of an earlier step (its ``io.json``)
* ``$<var>``                 a user value passed via ``--set <var>=<value>``
* anything else              a literal

Steps may declare an ``as:`` alias — the name later steps' refs use (and the
key under which the step's outputs, artifacts, and provenance are recorded).
Without ``as:``, the plugin name is the alias. Aliases must be unique, so a
plugin may appear more than once in a pipeline.

Before any step runs, the pipeline is validated fail-fast (``PipelineError``
on the first problem): plugin names against the registry, ``adapter.yaml``
presence for external steps (pipelines run external steps through the
adapter), ref structure (``<step>.outputs.<name>`` must name an *earlier*
step and one of its declared named outputs), and ``$var`` refs must have a
matching ``--set`` value. ``record.<path>`` existence is checked when the
step runs (earlier in-process steps may populate the field).

Steps run sequentially (single node). A step may be an in-process plugin
(mutates the record directly, receiving merged settings via
``ctx.settings``) or an external plugin (run through the universal adapter,
which captures I/O to ``io.json``). The pipeline stops at the first
non-``ok`` step; the adapter quarantines that step's generated files to
``cache/failures/``. The record is saved on **both** success and failure
(partial in-process work + provenance are kept); on success a summary +
artifact copies are also written to ``exports/<record_id>/<pipeline>/``.

Settings precedence (see ``docs/settings.md``): ``--set`` overrides >
pipeline step ``settings:`` > user file ``PIFBIF_ROOT/.pifbif.yaml`` >
``adapter.yaml`` ``defaults:`` > tool defaults.
"""

from __future__ import annotations

import json
import logging
import shutil
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

from pifbif import adapter
from pifbif.config import Config
from pifbif.locks import RunLock, RunLockError
from pifbif.models import ProteinRecord, ProvenanceEntry
from pifbif.plugins.base import PluginContext
from pifbif.plugins.install import is_installed
from pifbif.runner import PluginRunner, ensure_run_env

log = logging.getLogger("pifbif.pipelines")


class PipelineError(Exception):
    """Raised when a pipeline definition is missing or invalid."""


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def pipelines_dir(config: Config) -> Path:
    """The directory holding pipeline definitions (``pipelines/`` at repo root)."""
    return config.paths.root / "pipelines"


def list_pipelines(config: Config) -> list[str]:
    """Names (file stems) of all ``pipelines/*.yaml`` definitions, sorted."""
    d = pipelines_dir(config)
    if not d.exists():
        return []
    return sorted(p.stem for p in d.glob("*.yaml") if p.is_file())


def load_pipeline(name: str, config: Config) -> dict:
    """Load and structurally validate ``pipelines/<name>.yaml``.

    Semantic checks (plugin names, refs, ``$vars``) live in
    ``validate_pipeline`` — they need the registry, the record, and the
    run-time overrides.
    """
    path = pipelines_dir(config) / f"{name}.yaml"
    if not path.exists():
        raise PipelineError(f"no pipeline {name!r} (looked in {path})")
    data = yaml.safe_load(path.read_text()) or {}
    if not isinstance(data, dict):
        raise PipelineError(f"pipeline {name!r} must be a mapping")
    batch = data.get("batch", False)
    if batch is not None and not isinstance(batch, bool):
        raise PipelineError(f"pipeline {name!r}: 'batch' must be a boolean")
    steps = data.get("steps")
    if not isinstance(steps, list) or not steps:
        raise PipelineError(f"pipeline {name!r} must have a non-empty 'steps' list")
    aliases: set[str] = set()
    for i, step in enumerate(steps, start=1):
        if not isinstance(step, dict) or "plugin" not in step:
            raise PipelineError(f"pipeline {name!r} step {i} needs a 'plugin' key")
        plugin = step["plugin"]
        if not isinstance(plugin, str) or not plugin:
            raise PipelineError(f"pipeline {name!r} step {i}: 'plugin' must be a non-empty string")
        alias = step.get("as", plugin)
        if not isinstance(alias, str) or not alias:
            raise PipelineError(f"pipeline {name!r} step {i}: 'as' must be a non-empty string")
        if alias in aliases:
            raise PipelineError(f"pipeline {name!r}: duplicate step alias {alias!r} (step {i})")
        aliases.add(alias)
        for key in ("inputs", "settings"):
            val = step.get(key)
            if val is not None and not isinstance(val, dict):
                raise PipelineError(f"pipeline {name!r} step {i}: '{key}' must be a mapping")
    return data


# ---------------------------------------------------------------------------
# Fail-fast validation
# ---------------------------------------------------------------------------

def _check_ref(value: Any, prior: dict[str, set[str]], overrides: dict[str, Any],
               where: str) -> None:
    """Validate one ref value against the earlier steps' declared outputs.

    ``record.<path>`` refs are only checked for syntax here (existence is
    checked when the step runs — an earlier in-process step may populate the
    field). ``<step>.outputs.<name>`` refs must name an earlier step and one
    of its declared named outputs. ``$var`` refs need a ``--set`` value.
    Non-string values are literals.
    """
    if not isinstance(value, str):
        return
    if value.startswith("record."):
        if not value[len("record."):]:
            raise PipelineError(f"{where}: bad record ref {value!r} (empty path)")
        return
    if ".outputs." in value:
        step_ref, out_name = value.split(".outputs.", 1)
        if step_ref not in prior:
            raise PipelineError(
                f"{where}: {value!r} references step {step_ref!r}, "
                "which is not an earlier step"
            )
        if out_name not in prior[step_ref]:
            raise PipelineError(
                f"{where}: {value!r} — step {step_ref!r} has no named output {out_name!r}"
            )
        return
    if value.startswith("$"):
        var = value[1:]
        if var not in overrides:
            raise PipelineError(f"{where}: {value!r} needs a --set {var}=... value")


def validate_pipeline(
    name: str,
    spec: dict,
    registry,
    record: ProteinRecord,
    overrides: dict[str, Any],
) -> None:
    """Fail-fast validation of a loaded pipeline, before any step runs.

    Raises ``PipelineError`` on the first problem: unknown plugin, external
    step without ``adapter.yaml`` (pipelines run external steps through the
    adapter), or an unresolvable ref in a step's ``inputs``/``settings`` or
    in an adapter input default the pipeline does not override.
    """
    prior: dict[str, set[str]] = {}  # alias -> declared named outputs
    for i, step in enumerate(spec["steps"], start=1):
        plugin_name = step["plugin"]
        alias = step.get("as", plugin_name)
        where = f"pipeline {name!r} step {i} ({alias})"
        plugin = registry.get(plugin_name)
        if plugin is None:
            raise PipelineError(f"{where}: unknown plugin {plugin_name!r}")
        cfg = None
        if plugin.is_external:
            cfg = (
                adapter.load_adapter_config(plugin.plugin_dir)
                if plugin.plugin_dir is not None
                else None
            )
            if cfg is None:
                raise PipelineError(
                    f"{where}: external plugin {plugin_name!r} has no adapter.yaml; "
                    "pipelines run external steps through the adapter "
                    "(add pifbif/plugins/<name>/adapter.yaml)"
                )
        provided = set((step.get("inputs") or {}).keys())
        values: dict[str, Any] = {}
        values.update(step.get("inputs") or {})
        values.update(step.get("settings") or {})
        if cfg is not None:
            for inspec in cfg.inputs:
                if inspec.name not in provided and inspec.default is not None:
                    values[f"input {inspec.name!r} default"] = inspec.default
        for key, value in values.items():
            _check_ref(value, prior, overrides, f"{where} {key}")
        prior[alias] = {n.name for n in cfg.outputs_named} if cfg is not None else set()


# ---------------------------------------------------------------------------
# Batch pipelines
# ---------------------------------------------------------------------------

def _check_batch_ref(value: Any, overrides: dict[str, Any], where: str) -> None:
    """Validate a ref in a batch pipeline: literals and ``$var`` only.

    Batch pipelines operate on a *set* of records, so there is no single
    record to reference (``record.<path>``) and in-process steps declare no
    named outputs (``<step>.outputs.<name>``).
    """
    if not isinstance(value, str):
        return
    if value.startswith("record."):
        raise PipelineError(
            f"{where}: record refs are not allowed in batch pipelines "
            "(steps receive the whole batch via ctx.records)"
        )
    if ".outputs." in value:
        raise PipelineError(
            f"{where}: step-output refs are not allowed in batch pipelines"
        )
    if value.startswith("$"):
        var = value[1:]
        if var not in overrides:
            raise PipelineError(f"{where}: {value!r} needs a --set {var}=... value")


def validate_batch_pipeline(
    name: str,
    spec: dict,
    registry,
    overrides: dict[str, Any],
) -> None:
    """Fail-fast validation of a batch pipeline, before any step runs.

    Batch pipelines (``batch: true``) run in-process steps over the whole
    record set: external steps are not supported (the adapter is
    single-record), and refs may only be literals or ``$var`` values.
    """
    for i, step in enumerate(spec["steps"], start=1):
        plugin_name = step["plugin"]
        alias = step.get("as", plugin_name)
        where = f"pipeline {name!r} step {i} ({alias})"
        plugin = registry.get(plugin_name)
        if plugin is None:
            raise PipelineError(f"{where}: unknown plugin {plugin_name!r}")
        if plugin.is_external:
            raise PipelineError(
                f"{where}: batch pipelines run in-process steps only "
                f"(external plugin {plugin_name!r} is not supported)"
            )
        values: dict[str, Any] = {}
        values.update(step.get("inputs") or {})
        values.update(step.get("settings") or {})
        for key, value in values.items():
            _check_batch_ref(value, overrides, f"{where} {key}")


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------

@dataclass
class StepResult:
    plugin: str
    alias: str
    status: str
    error: str | None = None
    outputs: dict[str, str] = field(default_factory=dict)


@dataclass
class PipelineResult:
    name: str
    status: str  # "ok" | "error"
    steps: list[StepResult] = field(default_factory=list)
    failed_step: str | None = None
    failures_dir: Path | None = None


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------

def run_pipeline(
    name: str,
    record: ProteinRecord,
    config: Config,
    http,
    registry,
    overrides: dict[str, Any] | None = None,
    auto_create_env: bool | None = None,
) -> PipelineResult:
    """Run a named pipeline on a record. Stops at the first failing step.

    The definition is validated fail-fast (``PipelineError``) before any step
    runs. The record is saved on both success and failure, so partial
    in-process work and provenance from earlier steps are never lost.

    ``auto_create_env``: explicit per-invocation override for run-time conda
    env auto-create (the CLI ``--no-auto-create-env`` flag); ``None`` defers
    to the config (see ``runner.ensure_run_env``).
    """
    spec = load_pipeline(name, config)
    overrides = overrides or {}
    validate_pipeline(name, spec, registry, record, overrides)
    runner = PluginRunner(config, http, auto_create_env=auto_create_env)

    steps: list[StepResult] = []
    upstream: dict[str, dict] = {}  # keyed by step alias

    for i, step in enumerate(spec["steps"], start=1):
        plugin_name = step["plugin"]
        alias = step.get("as", plugin_name)
        plugin = registry.get(plugin_name)

        # Fresh record view so refs see mutations from earlier steps.
        record_data = json.loads(record.to_json())

        if plugin.is_external:
            if not is_installed(plugin, config):
                err = (f"plugin {plugin.name!r} not installed; "
                       f"run `pifbif plugins install {plugin.name}` first")
                steps.append(StepResult(plugin=plugin.name, alias=alias,
                                        status="error", error=err))
                _save_record(config, record)
                return PipelineResult(name=name, status="error", steps=steps,
                                      failed_step=alias)
            # Run-time env provisioning (P2): external steps go straight to
            # the adapter (bypassing PluginRunner.preflight), so gate the
            # conda env here too — auto-create it when missing + enabled.
            env = config.conda_env_override(plugin.name) or plugin.conda_env
            reason = ensure_run_env(plugin, env, config, log,
                                    auto_create=auto_create_env)
            if reason is not None:
                steps.append(StepResult(plugin=plugin.name, alias=alias,
                                        status="error", error=reason))
                _save_record(config, record)
                return PipelineResult(name=name, status="error", steps=steps,
                                      failed_step=alias)
            step_inputs = {
                k: adapter.resolve_ref(v, record_data, upstream, overrides)
                for k, v in (step.get("inputs") or {}).items()
            }
            step_settings = {
                k: adapter.resolve_ref(v, record_data, upstream, overrides)
                for k, v in (step.get("settings") or {}).items()
            }
            workdir = config.cache_dir / "work" / record.record_id / alias
            io = adapter.run_step(
                plugin, record, config, workdir,
                inputs=step_inputs, settings=step_settings,
                user_settings=config.user_plugin_settings(plugin.name),
                upstream=upstream, overrides=overrides,
                context=f"pipeline-{name}-step{i}-{alias}",
            )
            status = io["status"]
            error = io.get("error")
            outputs = io.get("outputs", {})
            # Provenance for the adapter step (the runner is bypassed here);
            # keyed by the step alias so a plugin may appear twice.
            record.add_provenance(ProvenanceEntry(
                source=alias,
                status=status,
                version=plugin.version,
                fetched_at=http.now(),
                duration=round(io.get("duration", 0.0), 3),
                error=error,
                command=io.get("command"),
                env_fingerprint=io.get("env_fingerprint"),
            ))
            failures_dir = Path(io["failures_dir"]) if io.get("failures_dir") else None
        else:
            # In-process steps get the merged settings stack
            # (--set > step > user file) via ctx.settings.
            step_settings = {
                k: adapter.resolve_ref(v, record_data, upstream, overrides)
                for k, v in (step.get("settings") or {}).items()
            }
            merged = {
                **config.user_plugin_settings(plugin.name),
                **step_settings,
                **overrides,
            }
            ctx = PluginContext(config, http, record=record, settings=merged)
            result = runner.run(plugin, record, ctx, source=alias)
            status = result.status
            error = result.error
            outputs = {}
            failures_dir = None

        upstream[alias] = {"outputs": outputs, "status": status}
        if outputs:
            record.artifacts[alias] = list(outputs.values())
        steps.append(StepResult(plugin=plugin_name, alias=alias, status=status,
                                error=error, outputs=outputs))

        if status != "ok":
            # Keep partial in-process work + provenance from earlier steps.
            _save_record(config, record)
            return PipelineResult(name=name, status="error", steps=steps,
                                  failed_step=alias, failures_dir=failures_dir)

    # -- success -------------------------------------------------------------
    _save_record(config, record)
    _export_summary(name, record, config, steps)
    return PipelineResult(name=name, status="ok", steps=steps)


# ---------------------------------------------------------------------------
# Batch execution
# ---------------------------------------------------------------------------

def run_batch_pipeline(
    name: str,
    records: list[ProteinRecord],
    config: Config,
    http,
    registry,
    overrides: dict[str, Any] | None = None,
    batch_id: str | None = None,
    auto_create_env: bool | None = None,
) -> PipelineResult:
    """Run a batch pipeline (``batch: true``) over a set of records.

    Each in-process step receives the whole batch via ``ctx.records`` and
    the anchor record (the first record) via ``ctx.record``. Steps run
    sequentially and the pipeline stops at the first non-``ok`` step. All
    records are saved on both success and failure. ``batch_id`` (from the
    gather batch manifest) is exposed to steps via ``ctx.settings['batch_id']``
    when provided. ``auto_create_env`` is the per-invocation run-time conda
    env auto-create override (see ``run_pipeline``).
    """
    spec = load_pipeline(name, config)
    if not spec.get("batch"):
        raise PipelineError(
            f"pipeline {name!r} is not a batch pipeline (needs 'batch: true')"
        )
    if not records:
        raise PipelineError(f"pipeline {name!r}: empty batch")
    overrides = overrides or {}
    validate_batch_pipeline(name, spec, registry, overrides)
    runner = PluginRunner(config, http, auto_create_env=auto_create_env)

    steps: list[StepResult] = []
    anchor = records[0]

    # Concurrent-run safety: one process per batch (shared work dirs; the
    # manifest is last-writer-wins). The flock is released automatically if
    # this process dies, so a crashed run cannot wedge the batch.
    lock_key = _lock_key(batch_id or f"{name}:{anchor.record_id}")
    lock = RunLock(config.cache_dir / "locks" / f"{lock_key}.lock")
    try:
        lock.acquire()
    except RunLockError as exc:
        raise PipelineError(str(exc)) from exc

    try:
        for step in spec["steps"]:
            plugin_name = step["plugin"]
            alias = step.get("as", plugin_name)
            plugin = registry.get(plugin_name)

            step_settings = {
                k: adapter.resolve_ref(v, {}, {}, overrides)
                for k, v in (step.get("settings") or {}).items()
            }
            merged = {
                **config.user_plugin_settings(plugin.name),
                **step_settings,
                **overrides,
            }
            if batch_id is not None:
                merged["batch_id"] = batch_id
            ctx = PluginContext(
                config, http, record=anchor, records=list(records),
                settings=merged, overrides=overrides,
            )
            result = runner.run(plugin, anchor, ctx, source=alias)
            status = result.status
            error = result.error
            steps.append(StepResult(plugin=plugin_name, alias=alias,
                                    status=status, error=error))

            if status != "ok":
                for rec in records:
                    _save_record(config, rec)
                return PipelineResult(name=name, status="error", steps=steps,
                                      failed_step=alias)

        for rec in records:
            _save_record(config, rec)
        return PipelineResult(name=name, status="ok", steps=steps)
    finally:
        lock.release()


def _lock_key(key: str) -> str:
    """Make a batch id safe for use as a lock filename."""
    return "".join(c if c.isalnum() or c in "._-" else "_" for c in key)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _save_record(config: Config, record: ProteinRecord) -> Path:
    d = config.cache_dir / "records" / record.record_id
    d.mkdir(parents=True, exist_ok=True)
    path = d / "record.json"
    path.write_text(record.to_json())
    return path


def _copy_artifact(src: Path, out_dir: Path) -> Path | None:
    """Copy ``src`` into ``out_dir``, de-duplicating basename collisions."""
    if not src.exists():
        return None
    out_dir.mkdir(parents=True, exist_ok=True)
    dst = out_dir / src.name
    n = 1
    while dst.exists():
        dst = out_dir / f"{src.stem}_{n}{src.suffix}"
        n += 1
    shutil.copy2(str(src), str(dst))
    return dst


def _export_summary(name: str, record: ProteinRecord, config: Config,
                    steps: list[StepResult]) -> Path:
    """Write ``exports/<record_id>/<pipeline>/summary.md`` + artifact copies."""
    out_dir = config.exports_dir / record.record_id / name
    out_dir.mkdir(parents=True, exist_ok=True)

    lines = [
        f"# Pipeline: {name}",
        "",
        f"Record: {record.record_id}",
        "Status: ok",
        "",
        "| step | plugin | status | outputs |",
        "|---|---|---|---|",
    ]
    for i, s in enumerate(steps, start=1):
        outs = ", ".join(f"{k}: {v}" for k, v in s.outputs.items()) or "-"
        lines.append(f"| {i} | {s.plugin} | {s.status} | {outs} |")
        step_dir = out_dir / s.plugin
        for path in s.outputs.values():
            _copy_artifact(Path(path), step_dir)

    summary = out_dir / "summary.md"
    summary.write_text("\n".join(lines) + "\n")
    return summary
