"""Universal plugin adapter: run any external plugin from its ``adapter.yaml``.

One generic implementation for every plugin — **no plugin-specific code**.
Per-plugin behaviour lives entirely in ``pifbif/plugins/<name>/adapter.yaml``::

    binary: boltz                      # executable inside the conda env
    args:                              # argv template (placeholders ``{…}``)
      - predict
      - "{input_dir}/protein.yaml"
      - --out_dir
      - "{output_dir}"
      - --devices
      - "{setting:devices}"
      - --recycling_steps
      - "{setting:recycling_steps}"
    defaults:                          # default values for settings (scalars)
      devices: cpu
      recycling_steps: 20
    inputs:                            # named data inputs
      - name: sequence
        type: fasta                   # pdb | fasta | file | json | value
        default: record.sequence.seq  # ref or literal
        dest: "{input_dir}/seq.fasta" # materialized file (``value``: none)
    renders:                           # template files (placeholders ``{{…}}``)
      - template: templates/protein.yaml.tmpl
        dest: "{input_dir}/protein.yaml"
    outputs:
      auto: true                       # workdir before/after diff
      named:                           # named globs
        - name: predicted_structure
          glob: "{output_dir}/**/*_model_0.cif"

The adapter:

1. resolves input values (record refs / upstream ``io.json`` / ``--set`` /
   literals),
2. materializes input files + renders templates into the workdir,
3. builds the argv and runs ``conda run --no-capture-output -n <env> <argv>``,
4. captures outputs (workdir diff + named globs) into ``io.json`` and
   ``result.json`` (the existing runner contract).

On failure the files the plugin generated are moved to
``cache/failures/<UTCstamp>-<context>/`` so a failed run leaves no debris in
the workdir (the user can delete the failures folder).

Placeholder syntax
------------------
* ``args``: ``{input:<name>}``, ``{setting:<name>}``, ``{input_dir}``,
  ``{output_dir}``, ``{workdir}``, ``{record_id}``
* templates (``renders``): ``{{input:<name>}}``, ``{{setting:<name>}}``,
  ``{{record:<dotted.path>}}``, ``{{record_id}}``
* input values / settings (adapter defaults and pipeline steps):
  ``record.<dotted.path>`` (``[N]`` index ok), ``<step>.outputs.<name>``,
  ``$<var>`` (a ``--set`` value), or a literal.

Settings precedence (highest wins)
----------------------------------
1. ``--set`` overrides (run-time, ``overrides``)
2. pipeline step ``settings:`` (``settings``)
3. user file ``PIFBIF_ROOT/.pifbif.yaml`` → ``plugins.<name>`` (``user_settings``)
4. ``adapter.yaml`` ``defaults:``
5. tool defaults (whatever the binary itself applies)

Setting keys that are not in ``defaults`` and not referenced by any
``{setting:…}`` / ``{{setting:…}}`` template are passed through but produce
a warning (they never fail a run).
"""

from __future__ import annotations

import glob as _glob
import hashlib
import json
import logging
import os
import re
import shutil
import subprocess
import time
import urllib.request
from dataclasses import dataclass, field
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import yaml

from pifbif.config import Config
from pifbif.models import ProteinRecord
from pifbif.plugins.base import BasePlugin

log = logging.getLogger("pifbif.adapter")

# Timeout for adapter subprocesses; 0 = no timeout (heavy jobs can be long).
# (Single definition — pifbif/runner.py imports it from here.)
PLUGIN_TIMEOUT_ENV = "PIFBIF_PLUGIN_TIMEOUT"


# Per-process cache for env_fingerprint: {env_name: (fingerprint, monotonic_ts)}.
# An env's package set does not change during a run, and each call otherwise
# costs a conda subprocess; the TTL bounds staleness after env updates.
_ENV_FINGERPRINT_CACHE: dict[str, tuple[str, float]] = {}
_ENV_FINGERPRINT_TTL = 3600.0


def env_fingerprint(env_name: str) -> str:
    """Stable hash of ``conda list -n <env>`` (package set identity).

    Cached per process for ``_ENV_FINGERPRINT_TTL`` seconds; failures are
    not cached (a transient conda failure should not pin ``unknown:``).
    """
    now = time.monotonic()
    hit = _ENV_FINGERPRINT_CACHE.get(env_name)
    if hit is not None and now - hit[1] < _ENV_FINGERPRINT_TTL:
        return hit[0]
    try:
        out = subprocess.run(
            ["conda", "list", "-n", env_name],
            capture_output=True, text=True, timeout=60, check=True,
        ).stdout
    except (subprocess.SubprocessError, OSError, FileNotFoundError):
        return f"unknown:{env_name}"
    fp = hashlib.sha1(out.encode()).hexdigest()[:12]
    _ENV_FINGERPRINT_CACHE[env_name] = (fp, now)
    return fp

# Files the adapter itself writes into the workdir (excluded from auto outputs).
_ADAPTER_FILES = ("io.json", "result.json")


class AdapterError(Exception):
    """Raised when an adapter config is invalid or a step cannot run."""


# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

@dataclass
class InputSpec:
    """A named data input declared in ``adapter.yaml``."""

    name: str
    type: str = "value"  # pdb | fasta | file | json | value
    default: str | None = None  # ref or literal
    dest: str | None = None  # materialization target (placeholders ok)


@dataclass
class RenderSpec:
    """A template file rendered into the workdir."""

    template: str  # relative to the plugin dir
    dest: str  # placeholders ok


@dataclass
class NamedOutput:
    """A named output captured by a glob."""

    name: str
    glob: str


@dataclass
class AdapterConfig:
    """Parsed ``adapter.yaml`` for one plugin."""

    binary: str
    args: list[str] = field(default_factory=list)
    defaults: dict[str, Any] = field(default_factory=dict)
    inputs: list[InputSpec] = field(default_factory=list)
    renders: list[RenderSpec] = field(default_factory=list)
    outputs_auto: bool = True
    outputs_named: list[NamedOutput] = field(default_factory=list)


def _load_adapter_config_file(path: Path) -> AdapterConfig | None:
    """Load an adapter config from a YAML file path, or ``None`` if absent."""
    path = Path(path)
    if not path.exists():
        return None
    data = yaml.safe_load(path.read_text()) or {}
    if not isinstance(data, dict):
        raise AdapterError(f"adapter config {path} must be a mapping")
    binary = data.get("binary")
    if not binary or not isinstance(binary, str):
        raise AdapterError(f"adapter config {path} needs a 'binary' string")
    args = data.get("args", [])
    if not isinstance(args, list) or not all(isinstance(a, str) for a in args):
        raise AdapterError(f"adapter config {path}: 'args' must be a list of strings")
    defaults = data.get("defaults", {}) or {}
    if not isinstance(defaults, dict):
        raise AdapterError(f"adapter config {path}: 'defaults' must be a mapping")
    inputs: list[InputSpec] = []
    for i in data.get("inputs", []) or []:
        if not isinstance(i, dict) or "name" not in i:
            raise AdapterError(f"adapter config {path}: each input needs a 'name'")
        inputs.append(
            InputSpec(
                name=str(i["name"]),
                type=str(i.get("type", "value")),
                default=i.get("default"),
                dest=i.get("dest"),
            )
        )
    renders: list[RenderSpec] = []
    for r in data.get("renders", []) or []:
        if not isinstance(r, dict) or "template" not in r or "dest" not in r:
            raise AdapterError(f"adapter config {path}: each render needs 'template' and 'dest'")
        renders.append(RenderSpec(template=str(r["template"]), dest=str(r["dest"])))
    outputs = data.get("outputs", {}) or {}
    outputs_auto = bool(outputs.get("auto", True))
    outputs_named: list[NamedOutput] = []
    for n in outputs.get("named", []) or []:
        if not isinstance(n, dict) or "name" not in n or "glob" not in n:
            raise AdapterError(f"adapter config {path}: each named output needs 'name' and 'glob'")
        outputs_named.append(NamedOutput(name=str(n["name"]), glob=str(n["glob"])))
    return AdapterConfig(
        binary=binary,
        args=args,
        defaults=defaults,
        inputs=inputs,
        renders=renders,
        outputs_auto=outputs_auto,
        outputs_named=outputs_named,
    )


def load_adapter_config(plugin_dir: Path) -> AdapterConfig | None:
    """Load ``adapter.yaml`` from a plugin dir, or ``None`` if absent."""
    return _load_adapter_config_file(Path(plugin_dir) / "adapter.yaml")


# ---------------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------------

_SETTING_ARG_RE = re.compile(r"\{setting:([^}]+)\}")
_SETTING_TPL_RE = re.compile(r"\{\{setting:([^}]+)\}\}")


def declared_settings(cfg: AdapterConfig, plugin_dir: Path) -> set[str]:
    """Setting names the adapter actually uses: ``defaults`` + template refs.

    A setting is "declared" if it appears in ``defaults:`` or is referenced
    from the ``args:`` template (``{setting:<name>}``) or a rendered template
    (``{{setting:<name>}}``).
    """
    names = set(cfg.defaults)
    for a in cfg.args:
        names.update(_SETTING_ARG_RE.findall(a))
    for r in cfg.renders:
        tpl = Path(plugin_dir) / r.template
        if tpl.exists():
            names.update(_SETTING_TPL_RE.findall(tpl.read_text()))
    return names


def _coerce_to_type(value: Any, default: Any) -> Any:
    """Coerce a string ``value`` to the type of ``default`` (best effort).

    ``--set`` values arrive as strings; the adapter ``defaults`` define the
    expected type. Non-string values pass through unchanged. If the value is
    a string and the default is int/float/bool, attempt a conversion; on
    failure the original string is returned (the caller may validate/warn).
    """
    if not isinstance(value, str) or default is None:
        return value
    target = type(default)
    if target is bool:
        low = value.strip().lower()
        if low in ("1", "true", "yes", "on"):
            return True
        if low in ("0", "false", "no", "off"):
            return False
        return value
    if target is int:
        try:
            return int(value.strip())
        except ValueError:
            return value
    if target is float:
        try:
            return float(value.strip())
        except ValueError:
            return value
    return value


def resolve_settings(
    cfg: AdapterConfig,
    settings: dict[str, Any],
    user_settings: dict[str, Any],
    overrides: dict[str, Any],
) -> dict[str, Any]:
    """Merge the settings stack: ``overrides`` > ``settings`` > ``user_settings`` > ``defaults``.

    Keys absent from ``defaults`` pass through at their source's precedence.
    String values (e.g. from ``--set``) are coerced to the type of the
    corresponding default, so downstream code can rely on the declared type.
    """
    resolved: dict[str, Any] = {}
    for key, default in cfg.defaults.items():
        if key in overrides:
            resolved[key] = overrides[key]
        elif key in settings:
            resolved[key] = settings[key]
        elif key in user_settings:
            resolved[key] = user_settings[key]
        else:
            resolved[key] = default
        resolved[key] = _coerce_to_type(resolved[key], default)
    # extra settings not in defaults: first source wins (user < step < --set)
    for key, val in user_settings.items():
        resolved.setdefault(key, val)
    for key, val in settings.items():
        resolved.setdefault(key, val)
    for key, val in overrides.items():
        resolved.setdefault(key, val)
    return resolved


# ---------------------------------------------------------------------------
# Reference resolution
# ---------------------------------------------------------------------------

def _record_value(record_data: dict, path: str) -> Any:
    """Walk a dotted path (with ``[N]`` list indices) through the record JSON."""
    parts = re.findall(r"[^.\[\]]+|\[\d+\]", path)
    cur: Any = record_data
    for part in parts:
        if part.startswith("[") and part.endswith("]"):
            idx = int(part[1:-1])
            if not isinstance(cur, list) or idx >= len(cur):
                raise AdapterError(f"bad list index in record ref 'record.{path}'")
            cur = cur[idx]
        else:
            if not isinstance(cur, dict) or part not in cur:
                raise AdapterError(f"record has no field {part!r} in ref 'record.{path}'")
            cur = cur[part]
    return cur


def resolve_ref(ref: Any, record_data: dict, upstream: dict | None = None,
                overrides: dict | None = None) -> Any:
    """Resolve a reference to a value.

    * ``record.<dotted.path>``  -> a field of the record (``[N]`` index ok)
    * ``<step>.outputs.<name>`` -> a named output of an earlier step (io.json)
    * ``$<var>``                -> a user value passed via ``--set``
    * anything else             -> a literal (returned as-is)
    """
    if not isinstance(ref, str):
        return ref
    upstream = upstream or {}
    overrides = overrides or {}
    if ref.startswith("record."):
        return _record_value(record_data, ref[len("record."):])
    if ".outputs." in ref:
        step, rest = ref.split(".outputs.", 1)
        io = upstream.get(step)
        if io is None:
            raise AdapterError(f"unknown upstream step {step!r} in ref {ref!r}")
        outputs = io.get("outputs", {})
        if rest not in outputs:
            raise AdapterError(f"upstream step {step!r} has no output {rest!r}")
        return outputs[rest]
    if ref.startswith("$"):
        var = ref[1:]
        if var not in overrides:
            raise AdapterError(f"missing --set value for {var!r}")
        return overrides[var]
    return ref


# ---------------------------------------------------------------------------
# Materialization / rendering
# ---------------------------------------------------------------------------

def _str(v: Any) -> str:
    if v is None:
        return ""
    if isinstance(v, (dict, list)):
        return json.dumps(v)
    return str(v)


def _urlretrieve(url: str, dest: Path) -> None:
    """Fetch a URL to a local path (module-level so tests can fake it)."""
    urllib.request.urlretrieve(url, dest)


_PDB_ID_RE = re.compile(r"[0-9A-Za-z]{4}")


def _pdb_source(value: Any, cache_dir: Path) -> Path:
    """Resolve a ``pdb`` input value to a local file (fetching by PDB id)."""
    if isinstance(value, (str, Path)):
        p = Path(value)
        if p.exists():
            return p
        if _PDB_ID_RE.fullmatch(value):
            pdb_dir = cache_dir / "downloads" / "pdbs"
            pdb_dir.mkdir(parents=True, exist_ok=True)
            dest = pdb_dir / f"{value}.pdb"
            if not dest.exists():
                url = f"https://files.rcsb.org/download/{value}.pdb"
                _urlretrieve(url, dest)
            return dest
    raise AdapterError(f"cannot resolve pdb input {value!r} (need a PDB id or an existing file)")


def _resolve_file(value: Any, record_dir: Path) -> Path:
    """Resolve a ``file`` input value to an existing path (abs or rel to record dir)."""
    if not isinstance(value, str):
        raise AdapterError(f"file input must be a path string, got {value!r}")
    p = Path(value)
    if p.exists():
        return p
    cand = record_dir / value
    if cand.exists():
        return cand
    raise AdapterError(f"input file not found: {value!r}")


def _default_dest(spec: InputSpec) -> str:
    ext = {"pdb": "pdb", "fasta": "fasta", "json": "json", "file": "bin"}.get(spec.type, "dat")
    return f"{{input_dir}}/{spec.name}.{ext}"


def _materialize(spec: InputSpec, value: Any, workdir: Path, record_dir: Path,
                 cache_dir: Path) -> Path | None:
    """Materialize an input value to a file (``value`` type returns the value)."""
    if spec.type == "value":
        return None
    dest = _resolve_path(spec.dest or _default_dest(spec), workdir, None)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if spec.type == "pdb":
        shutil.copy2(str(_pdb_source(value, cache_dir)), str(dest))
    elif spec.type == "fasta":
        if isinstance(value, str) and Path(value).exists():
            shutil.copy2(value, str(dest))
        else:
            dest.write_text(f">{spec.name}\n{value}\n")
    elif spec.type == "file":
        shutil.copy2(str(_resolve_file(value, record_dir)), str(dest))
    elif spec.type == "json":
        dest.write_text(json.dumps(value, indent=2))
    else:
        raise AdapterError(f"unknown input type {spec.type!r} for input {spec.name!r}")
    return dest


_PATH_RE = re.compile(r"\{([^}]+)\}")


def _path_repl(inner: str, workdir: Path, record_id: str | None) -> str:
    inner = inner.strip()
    if inner == "input_dir":
        return str(workdir / "input")
    if inner == "output_dir":
        return str(workdir / "output")
    if inner == "workdir":
        return str(workdir)
    if inner == "record_id":
        return str(record_id)
    raise AdapterError(f"unknown path placeholder {{{inner}}}")


def _resolve_path(spec: str, workdir: Path, record_id: str | None) -> Path:
    return Path(_PATH_RE.sub(lambda m: _path_repl(m.group(1), workdir, record_id), spec))


_RENDER_RE = re.compile(r"\{\{([^}]+)\}\}")


def render_template(text: str, values: dict, record_data: dict, record_id: str) -> str:
    """Substitute ``{{…}}`` placeholders in a template.

    Placeholders: ``{{input:<name>}}``, ``{{setting:<name>}}``,
    ``{{record:<dotted.path>}}``, ``{{record_id}}``.
    """
    inputs = values["inputs"]
    input_paths = values["input_paths"]
    settings = values["settings"]

    def repl(m: re.Match) -> str:
        inner = m.group(1).strip()
        if inner == "record_id":
            return str(record_id)
        if ":" in inner:
            kind, name = inner.split(":", 1)
            kind, name = kind.strip(), name.strip()
            if kind == "input":
                if name not in inputs:
                    raise AdapterError(f"template references unknown input {name!r}")
                path = input_paths.get(name)
                return str(path) if path is not None else _str(inputs[name])
            if kind == "setting":
                if name not in settings:
                    raise AdapterError(f"template references unknown setting {name!r}")
                return _str(settings[name])
            if kind == "record":
                return _str(_record_value(record_data, name))
        raise AdapterError(f"unknown template placeholder {{{{{inner}}}}}")

    return _RENDER_RE.sub(repl, text)


def build_argv(cfg: AdapterConfig, values: dict, input_dir: Path, output_dir: Path,
               workdir: Path, record_id: str) -> list[str]:
    """Render the ``args`` template into a concrete argv."""
    inputs = values["inputs"]
    input_paths = values["input_paths"]
    settings = values["settings"]

    def repl(m: re.Match) -> str:
        inner = m.group(1).strip()
        if inner == "input_dir":
            return str(input_dir)
        if inner == "output_dir":
            return str(output_dir)
        if inner == "workdir":
            return str(workdir)
        if inner == "record_id":
            return str(record_id)
        if inner.startswith("input:"):
            name = inner[len("input:"):].strip()
            if name not in inputs:
                raise AdapterError(f"argv references unknown input {name!r}")
            path = input_paths.get(name)
            return str(path) if path is not None else _str(inputs[name])
        if inner.startswith("setting:"):
            name = inner[len("setting:"):].strip()
            if name not in settings:
                raise AdapterError(f"argv references unknown setting {name!r}")
            return _str(settings[name])
        raise AdapterError(f"unknown argv placeholder {{{inner}}}")

    return [_PATH_RE.sub(repl, a) for a in cfg.args]


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------

def _execute(cmd: list[str], env: dict, timeout: float | None) -> subprocess.CompletedProcess:
    """Run a command (module-level so tests can fake it)."""
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)


def _snapshot(workdir: Path) -> set[str]:
    """Relative paths of all files under ``workdir``."""
    return {p.relative_to(workdir).as_posix() for p in workdir.rglob("*") if p.is_file()}


def _quarantine(workdir: Path, new_files: set[str], cache_dir: Path, context: str) -> Path:
    """Move plugin-generated files to ``cache/failures/<stamp>-<context>/``."""
    stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
    fail_dir = cache_dir / "failures" / f"{stamp}-{context}"
    for rel in sorted(new_files):
        src = workdir / rel
        if src.exists():
            dst = fail_dir / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(src), str(dst))
    return fail_dir


def run_step(
    plugin: BasePlugin,
    record: ProteinRecord,
    config: Config,
    workdir: Path,
    inputs: dict[str, Any] | None = None,
    settings: dict[str, Any] | None = None,
    user_settings: dict[str, Any] | None = None,
    upstream: dict[str, dict] | None = None,
    overrides: dict[str, Any] | None = None,
    context: str = "",
    extra_env: dict[str, str] | None = None,
    config_path: Path | None = None,
) -> dict:
    """Run one plugin step through the universal adapter.

    Settings precedence: ``overrides`` (``--set``) > ``settings`` (pipeline
    step) > ``user_settings`` (``.pifbif.yaml``) > ``adapter.yaml defaults``.
    Unknown setting keys are warned about, never fatal.

    ``extra_env`` (e.g. ``CUDA_VISIBLE_DEVICES``, ``PIFBIF_UNIREF30``) is
    merged into the subprocess environment. ``config_path`` selects an
    alternative ``adapter.yaml`` (same plugin dir) instead of the default
    ``<plugin_dir>/adapter.yaml`` — used by the orchestrators, which drive
    the same binary with a different argv/layout than the standalone step.

    Returns the ``io.json`` payload (``status``, ``inputs``, ``outputs``, ...).
    On failure the plugin's generated files are quarantined to
    ``cache/failures/`` and the payload's ``status`` is ``"error"``.
    """
    if config_path is not None:
        cfg = _load_adapter_config_file(config_path)
        if cfg is None:
            raise AdapterError(f"no adapter config at {config_path}")
    else:
        cfg = load_adapter_config(plugin.plugin_dir)
        if cfg is None:
            raise AdapterError(f"no adapter.yaml for plugin {plugin.name!r}")
    inputs = inputs or {}
    settings = settings or {}
    user_settings = user_settings or {}
    upstream = upstream or {}
    overrides = overrides or {}

    workdir.mkdir(parents=True, exist_ok=True)
    input_dir = workdir / "input"
    output_dir = workdir / "output"
    input_dir.mkdir(exist_ok=True)
    output_dir.mkdir(exist_ok=True)
    record_dir = config.cache_dir / "records" / record.record_id
    record_id = record.record_id
    record_data = json.loads(record.to_json())

    # -- resolve settings (overrides > step > user > defaults) ---------------
    resolved_settings = resolve_settings(cfg, settings, user_settings, overrides)

    # -- validate setting keys (warn, don't fail) -----------------------------
    declared = declared_settings(cfg, plugin.plugin_dir)
    for source, mapping in (
        ("user file", user_settings),
        ("pipeline step", settings),
        ("--set", overrides),
    ):
        for key in mapping:
            if key not in declared:
                log.warning(
                    "plugin %s: unknown setting %r from %s "
                    "(not in adapter defaults or templates)",
                    plugin.name, key, source,
                )

    # -- resolve + materialize inputs ----------------------------------------
    resolved_inputs: dict[str, Any] = {}
    input_paths: dict[str, Path | None] = {}
    for spec in cfg.inputs:
        if spec.name in inputs:
            value = inputs[spec.name]
        elif spec.name in overrides:
            value = overrides[spec.name]
        elif spec.default is not None:
            value = resolve_ref(spec.default, record_data, upstream, overrides)
        else:
            raise AdapterError(
                f"no value for input {spec.name!r} (no default, not provided)"
            )
        resolved_inputs[spec.name] = value
        input_paths[spec.name] = (
            None if spec.type == "value"
            else _materialize(spec, value, workdir, record_dir, config.cache_dir)
        )

    values = {
        "inputs": resolved_inputs,
        "input_paths": input_paths,
        "settings": resolved_settings,
    }

    # -- render templates ----------------------------------------------------
    for r in cfg.renders:
        tpl_path = Path(plugin.plugin_dir) / r.template
        if not tpl_path.exists():
            raise AdapterError(f"template not found: {tpl_path}")
        rendered = render_template(tpl_path.read_text(), values, record_data, record_id)
        dest = _resolve_path(r.dest, workdir, record_id)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(rendered)

    # -- pre-snapshot --------------------------------------------------------
    pre = _snapshot(workdir)

    # -- build argv + run ----------------------------------------------------
    start = time.monotonic()
    argv = build_argv(cfg, values, input_dir, output_dir, workdir, record_id)
    env = os.environ.copy()
    repo_root = str(config.paths.root)
    env["PYTHONPATH"] = repo_root + os.pathsep + env.get("PYTHONPATH", "")
    env["PIFBIF_ROOT"] = repo_root
    # Caller-supplied env (e.g. CUDA_VISIBLE_DEVICES, PIFBIF_UNIREF30).
    if extra_env:
        env.update({str(k): str(v) for k, v in extra_env.items()})
    # Per-machine env override (.pifbif.yaml) wins over the manifest env name.
    env_name = config.conda_env_override(plugin.name) or plugin.conda_env
    cmd = ["conda", "run", "--no-capture-output", "-n", env_name, cfg.binary, *argv]
    # Per-stage timeout: the adapter's ``timeout`` setting (per-adapter
    # default, overridable via step settings / user file / --set) wins; the
    # global PIFBIF_PLUGIN_TIMEOUT env var is the fallback. 0 = no timeout.
    stage_timeout = float(resolved_settings.get("timeout", 0) or 0)
    if not stage_timeout:
        stage_timeout = float(os.environ.get(PLUGIN_TIMEOUT_ENV, "0") or 0)
    timeout = stage_timeout or None
    log.info("adapter running %s: %s", plugin.name, " ".join(cmd))
    error: str | None = None
    try:
        proc = _execute(cmd, env, timeout)
        if proc.returncode != 0:
            tail = (proc.stderr or proc.stdout or "")[-2000:]
            error = f"exit {proc.returncode}: {tail}"
    except subprocess.TimeoutExpired:
        error = f"timeout after {timeout}s"
    except (OSError, FileNotFoundError) as exc:
        error = str(exc)
    duration = time.monotonic() - start
    fingerprint = env_fingerprint(env_name)

    # -- post-snapshot + outputs --------------------------------------------
    post = _snapshot(workdir)
    new_files = post - pre

    named: dict[str, str] = {}
    for no in cfg.outputs_named:
        pattern = _resolve_path(no.glob, workdir, record_id)
        matches = sorted(_glob.glob(str(pattern), recursive=True))
        if matches:
            named[no.name] = matches[0]

    auto: dict[str, str] = {}
    if cfg.outputs_auto:
        for rel in sorted(new_files):
            if rel in _ADAPTER_FILES:
                continue
            auto[rel] = str(workdir / rel)

    outputs = {**auto, **named}
    status = "ok" if error is None else "error"

    # -- quarantine on failure ----------------------------------------------
    failures_dir: Path | None = None
    if error is not None:
        failures_dir = _quarantine(workdir, new_files, config.cache_dir, context or plugin.name)

    # -- write io.json + result.json (after snapshot: not in new_files) ------
    io = {
        "plugin": plugin.name,
        "record_id": record_id,
        "status": status,
        "error": error,
        "failures_dir": str(failures_dir) if failures_dir is not None else None,
        "command": " ".join(cmd),
        "duration": round(duration, 3),
        "env_fingerprint": fingerprint,
        "inputs": {k: (v if isinstance(v, (dict, list)) else _str(v)) for k, v in resolved_inputs.items()},
        "input_paths": {k: (str(v) if v is not None else None) for k, v in input_paths.items()},
        "settings": resolved_settings,
        "outputs": outputs,
    }
    (workdir / "io.json").write_text(json.dumps(io, indent=2))
    result = {
        "status": status,
        "error": error,
        "artifacts": list(outputs.values()),
    }
    (workdir / "result.json").write_text(json.dumps(result, indent=2))

    return io
