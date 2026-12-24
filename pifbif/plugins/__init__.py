"""Plugin registry and discovery.

Discovery order:
1. Built-in in-process plugins (modules in ``pifbif/plugins/`` exposing a
   ``BasePlugin`` subclass).
2. Manifest-based plugins: ``plugin.yaml`` in ``pifbif/plugins/<name>/``
   (built-in heavy plugins) and ``plugins/<name>/`` (user plugins).
3. Paths listed in ``plugins/plugins.yaml`` (``- path: /abs/path/to/plugin``).

A manifest with ``module:`` is imported in-process; a manifest with
``command:`` + ``conda_env:`` becomes an ``ExternalPlugin`` (subprocess).
"""

from __future__ import annotations

import importlib
import logging
from collections.abc import Iterable
from pathlib import Path

import yaml

from pifbif.config import Config
from pifbif.plugins.base import BasePlugin, PluginManifest

log = logging.getLogger("pifbif.plugins")

# In-process built-in modules (imported eagerly; each exposes a BasePlugin subclass).
BUILTIN_MODULES = (
    "pifbif.plugins.uniprot",
    "pifbif.plugins.interpro",
    "pifbif.plugins.pfam",
    "pifbif.plugins.string",
    "pifbif.plugins.kegg",
    "pifbif.plugins.brenda",
    # Key-free gather sources (verified 2026-12; see docs/databases.md):
    "pifbif.plugins.alphafold",
    "pifbif.plugins.pdb",
    "pifbif.plugins.pdbe",
    "pifbif.plugins.mobidb",
    "pifbif.plugins.oma",
    "pifbif.plugins.intact",
    "pifbif.plugins.reactome",
    "pifbif.plugins.quickgo",
    "pifbif.plugins.clinvar",
    "pifbif.plugins.taxonomy",
    "pifbif.plugins.epmc",
    "pifbif.plugins.openalex",
    "pifbif.plugins.hpa",
    "pifbif.plugins.chembl",
    "pifbif.plugins.analysis",
)


class ExternalPlugin(BasePlugin):
    """A plugin that only runs as a subprocess in its own conda env."""

    def __init__(self, manifest: PluginManifest, plugin_dir: Path,
                 conda_env: str | None = None):
        self.name = manifest.name
        self.version = manifest.version
        self.kind = manifest.kind
        # Effective conda env: a per-machine override (user settings) wins over
        # the manifest's canonical name; the manifest stays the source of truth.
        self.conda_env = conda_env if conda_env else manifest.conda_env
        self.command = manifest.command
        self.requires_gpu = manifest.requires_gpu
        self.min_storage_gb = manifest.min_storage_gb
        self.requires = manifest.requires
        self.default = manifest.default
        self.plugin_dir = plugin_dir
        self._manifest = manifest

    def manifest(self) -> PluginManifest:
        return self._manifest

    def run(self, record, ctx):  # pragma: no cover - runner handles subprocess
        raise NotImplementedError(
            f"{self.name} is an external plugin; use PluginRunner to execute it"
        )


class PluginRegistry:
    def __init__(self) -> None:
        self._plugins: dict[str, BasePlugin] = {}

    def register(self, plugin: BasePlugin) -> None:
        self._plugins[plugin.name] = plugin

    def get(self, name: str) -> BasePlugin | None:
        return self._plugins.get(name)

    def list(self) -> list[BasePlugin]:
        return sorted(self._plugins.values(), key=lambda p: p.name)

    def names(self) -> list[str]:
        return sorted(self._plugins)

    # -- discovery -----------------------------------------------------------

    def discover(self, config: Config) -> None:
        self._discover_builtins()
        self._discover_manifests(
            [
                Path(__file__).resolve().parent,  # pifbif/plugins/
                config.paths.root / "plugins",  # user plugins/
            ],
            config,
        )
        self._discover_plugins_yaml(config.paths.root / "plugins" / "plugins.yaml", config)

    def _discover_builtins(self) -> None:
        for mod_name in BUILTIN_MODULES:
            try:
                mod = importlib.import_module(mod_name)
            except ImportError as exc:
                log.warning("cannot import built-in plugin %s: %s", mod_name, exc)
                continue
            for attr in vars(mod).values():
                if (
                    isinstance(attr, type)
                    and issubclass(attr, BasePlugin)
                    and attr is not BasePlugin
                    and attr is not ExternalPlugin
                    and getattr(attr, "name", "base") != "base"
                ):
                    self.register(attr())

    def _discover_manifests(self, dirs: Iterable[Path], config: Config | None = None) -> None:
        for d in dirs:
            if not d.is_dir():
                continue
            for sub in sorted(d.iterdir()):
                manifest_path = sub / "plugin.yaml"
                if sub.is_dir() and manifest_path.exists():
                    self._register_manifest(manifest_path, sub, config)

    def _discover_plugins_yaml(self, path: Path, config: Config | None = None) -> None:
        if not path.exists():
            return
        data = yaml.safe_load(path.read_text()) or {}
        for entry in data.get("plugins", []):
            p = Path(entry.get("path", "")).expanduser()
            manifest_path = p / "plugin.yaml"
            if manifest_path.exists():
                self._register_manifest(manifest_path, p, config)
            else:
                log.warning("plugins.yaml entry %s has no plugin.yaml", p)

    def _register_manifest(self, manifest_path: Path, plugin_dir: Path,
                           config: Config | None = None) -> None:
        try:
            manifest = PluginManifest.load(manifest_path)
        except Exception as exc:  # bad manifest should not break discovery
            log.warning("bad manifest %s: %s", manifest_path, exc)
            return
        if manifest.name in self._plugins:
            return
        if manifest.module:
            try:
                mod = importlib.import_module(manifest.module)
                for attr in vars(mod).values():
                    if (
                        isinstance(attr, type)
                        and issubclass(attr, BasePlugin)
                        and attr is not BasePlugin
                        and getattr(attr, "name", "") == manifest.name
                    ):
                        self.register(attr())
                        return
            except ImportError as exc:
                log.warning("cannot import plugin module %s: %s", manifest.module, exc)
        if manifest.command and manifest.conda_env:
            # Per-machine conda env override (user settings) wins over the
            # manifest's canonical name; every call site reads plugin.conda_env.
            override = config.conda_env_override(manifest.name) if config is not None else None
            self.register(ExternalPlugin(manifest, plugin_dir, conda_env=override))
        else:
            log.warning(
                "plugin %s has neither module nor command+conda_env; skipped",
                manifest.name,
            )


# Per-process registry cache, keyed by the Config object's identity. The
# heavy orchestrators call default_registry() on every BOLTZ2 / contact /
# HADDOCK3 stage (dozens of times per pair); discovery is a full plugin-dir
# scan + manifest loads + module imports, so we build it once per config.
# The stored Config reference keeps its id() stable (no id reuse after GC).
_REGISTRY_CACHE: dict[int, tuple[Config, PluginRegistry]] = {}


def default_registry(config: Config) -> PluginRegistry:
    entry = _REGISTRY_CACHE.get(id(config))
    if entry is not None:
        return entry[1]
    reg = PluginRegistry()
    reg.discover(config)
    _REGISTRY_CACHE[id(config)] = (config, reg)
    return reg


def clear_registry_cache() -> None:
    """Drop all cached registries (test hook / config reload)."""
    _REGISTRY_CACHE.clear()
