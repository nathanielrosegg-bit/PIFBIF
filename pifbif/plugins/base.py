"""Plugin base classes, manifest, context, and result types.

Every plugin inherits ``BasePlugin`` (AGENTS.md). A plugin is either:

* **in-process** — runs inside the main PIFBIF environment (source plugins,
  light analysis, exports); or
* **external** — declared with a ``conda_env`` + ``command`` in its
  ``plugin.yaml`` manifest and executed as a subprocess via
  ``conda run -n <env> <command>`` (heavy plugins).

External plugin contract: the runner passes ``--record <record.json>``,
``--workdir <cache/work/...>`` and ``--out <result.json>``; the plugin writes a
JSON result ``{"status": ..., "data": {...}, "artifacts": [...]}`` to ``--out``.
"""

from __future__ import annotations

import logging
from abc import ABC, abstractmethod
from enum import Enum
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, Field

from pifbif.config import Config
from pifbif.http import HttpClient
from pifbif.models import ProteinRecord


class PluginKind(str, Enum):
    SOURCE = "source"
    ANALYSIS = "analysis"
    EXPORT = "export"
    HEAVY = "heavy"


class PluginRequirements(BaseModel):
    python: str | None = None  # e.g. ">=3.10"
    gpu: str | None = None  # "nvidia" | "amd" | "any"
    cuda: str | None = None
    rocm: str | None = None


class InstallSpec(BaseModel):
    """How ``pifbif plugins install <name>`` provisions an external plugin.

    ``type`` is ``git`` (clone ``url`` into ``plugin_dir/source``), ``conda``
    (create the env from ``packages`` + ``channels``; when a git ``url`` is
    also declared, the repo is cloned and installed into the env — the env
    file carries the runtime stack, the repo carries the tool itself),
    ``download`` (fetch
    ``url`` into ``cache/downloads/<name>`` — or use a local ``file://``
    archive — then either copy ``binary`` into the env, or treat the archive
    as a source distribution: ``entry`` exposes a ``<name>`` shim that runs
    ``python <entry>`` from ``plugin_dir/source``, a ``setup.py`` /
    ``pyproject.toml`` root is ``pip install -e``'d, or ``requirements.txt``
    is ``pip install -r``'d), ``pip`` (create the env from ``packages`` /
    ``env_file`` / a minimal python env and ``pip install`` the declared
    ``pip`` requirements into it — no source download, e.g. ``haddock3``
    from PyPI), or ``manual`` (user provisions the artifact,
    e.g. into ``plugin_dir/source``; we create the env and expose a declared
    ``entry`` shim or ``binary`` when present). ``env_file`` (relative to the
    plugin dir, or inside a git
    clone) is used for ``conda env create -f`` when present. ``python`` pins
    the python version of the minimal env created for source distributions.
    ``pip`` is a list of pip requirements installed into the env after
    provisioning, honoured in every env-creation path (git, conda, download,
    manual, pip) — for the git type it replaces ``pip install -e <clone>``.
    ``packages``/``channels``
    are honoured in every env-creation path (git, conda, download, manual) —
    e.g. ``openjdk`` for a JVM tool installed from a git repo. ``setup`` is
    a shell command run in ``plugin_dir/source`` after provisioning (under
    the plugin's conda env when it exists, else with the system ``sh``) —
    e.g. to unpack a bundled archive. ``size_gb`` is the approximate
    download footprint for reporting.
    """

    type: str = "conda"  # git | conda | download | manual | pip
    url: str | None = None  # git repo / archive / reference page
    ref: str | None = None  # git branch or tag
    env_file: str | None = None  # relative to the plugin dir (or inside the clone)
    packages: list[str] = Field(default_factory=list)  # conda package names
    channels: list[str] = Field(default_factory=list)  # conda channels
    binary: str | None = None  # executable name inside a download archive
    entry: str | None = None  # script (relative to source root) exposed as a shim
    python: str | None = None  # python version for the minimal env (e.g. "3.10")
    pip: list[str] = Field(default_factory=list)  # pip requirements installed into the env
    setup: str | None = None  # shell command run in plugin_dir/source after provisioning
    size_gb: float = 0.0
    notes: str = ""


class PluginManifest(BaseModel):
    """Parsed ``plugin.yaml`` — the source of truth for env + requirements."""

    name: str
    version: str = "0.1.0"
    kind: PluginKind = PluginKind.SOURCE
    description: str = ""
    conda_env: str | None = None
    env_file: str | None = None  # relative to the plugin dir
    requires_gpu: bool = False
    min_storage_gb: float = 0.0
    requires: PluginRequirements = Field(default_factory=PluginRequirements)
    command: str | None = None  # external plugin entry (subprocess)
    module: str | None = None  # in-process plugin module (e.g. pifbif.plugins.uniprot)
    input: str | None = None
    output: str | None = None
    default: bool = True  # run by default in gather
    install: InstallSpec | None = None  # how `pifbif plugins install` provisions it
    extra: dict[str, Any] = Field(default_factory=dict)

    @classmethod
    def load(cls, path: Path) -> PluginManifest:
        data = yaml.safe_load(path.read_text()) or {}
        known = set(cls.model_fields)  # pydantic v2: model_fields is a dict
        extra = {k: v for k, v in data.items() if k not in known}
        return cls(**{k: v for k, v in data.items() if k in known}, extra=extra)


class PluginContext:
    """Everything a plugin may need at run time."""

    def __init__(
        self,
        config: Config,
        http: HttpClient,
        record: ProteinRecord | None = None,
        log: logging.Logger | None = None,
        settings: dict[str, Any] | None = None,
        overrides: dict[str, Any] | None = None,
        records: list[ProteinRecord] | None = None,
    ):
        self.config = config
        self.http = http
        self.record = record
        # Batch pipelines: the full record set the pipeline operates on
        # (``record`` is the anchor — the first record of the batch).
        self.records = records
        self.log = log or logging.getLogger("pifbif")
        self.cache_dir = config.cache_dir
        self.exports_dir = config.exports_dir
        # Merged plugin settings for this run (highest precedence already
        # applied): --set overrides > pipeline step settings > user file.
        # In-process plugins read them here; external plugins receive them
        # through the adapter (see pifbif/adapter.py).
        self.settings = settings or {}
        # Raw run-time ``--set`` values (top of the settings stack); the
        # adapter also uses them to resolve ``$var`` refs and input overrides.
        self.overrides = overrides or {}

    def record_dir(self) -> Path:
        """cache/records/<record_id>/ — raw payloads + record.json live here."""
        d = self.cache_dir / "records" / (self.record.record_id if self.record else "scratch")
        d.mkdir(parents=True, exist_ok=True)
        return d

    def workdir(self) -> Path:
        """cache/work/<record_id>/ — scratch space for plugin runs."""
        d = self.cache_dir / "work" / (self.record.record_id if self.record else "scratch")
        d.mkdir(parents=True, exist_ok=True)
        return d


class PluginResult(BaseModel):
    """Outcome of a plugin run. ``data`` merges into the record (see plugin)."""

    status: Literal["ok", "error", "skipped"]
    data: dict[str, Any] | None = None
    artifacts: list[str] = Field(default_factory=list)
    raw: dict[str, Any] | None = None  # raw payload -> raw/<source>.json
    duration: float = 0.0
    error: str | None = None
    command: str | None = None  # exact command executed (external runs)
    env_fingerprint: str | None = None  # conda env package-set hash


class BasePlugin(ABC):
    """Base class for all PIFBIF plugins."""

    name: str = "base"
    version: str = "0.1.0"
    kind: PluginKind = PluginKind.SOURCE
    requires_gpu: bool = False
    min_storage_gb: float = 0.0
    conda_env: str | None = None  # set -> external (subprocess) plugin
    # NOTE: BasePlugin is a plain ABC (not a pydantic model), so class-level
    # defaults must be plain values — ``Field(...)`` would leak a FieldInfo.
    requires: PluginRequirements | None = None  # None = no extra requirements
    command: str | None = None
    module: str | None = None
    default: bool = True
    plugin_dir: Path | None = None  # set for manifest-based plugins (holds plugin.yaml, env files, install marker)

    @abstractmethod
    def run(self, record: ProteinRecord, ctx: PluginContext) -> PluginResult:
        """Execute the plugin against ``record``; return a PluginResult."""

    def enabled(self, ctx: PluginContext) -> bool:
        """False -> plugin is skipped (recorded in provenance as 'skipped')."""
        return True

    def manifest(self) -> PluginManifest:
        return PluginManifest(
            name=self.name,
            version=self.version,
            kind=self.kind,
            conda_env=self.conda_env,
            requires_gpu=self.requires_gpu,
            min_storage_gb=self.min_storage_gb,
            requires=self.requires or PluginRequirements(),
            command=self.command,
            module=self.module,
            default=self.default,
        )

    @property
    def is_external(self) -> bool:
        return self.conda_env is not None
