"""Per-plugin tests for the 16 installable external plugins (P8).

One test per plugin, covering the full install lifecycle offline:

1. ``test_plugin_manifest`` — discovered as an external plugin with
   ``conda_env`` + ``command``, a valid install spec, and the right
   ``default`` flag (only DeepLoc 2.1 and SignalP 6.0 run by default; the
   other 14 are opt-in). Nothing is installed out of the box.
2. ``test_plugin_install_lifecycle`` — the CLI flow:
   listed as not installed -> ``pifbif run <name> <record>`` is refused ->
   ``pifbif plugins install <name>`` writes the install marker (no conda env
   is created in tests) -> the plugin's CLI flag opens up: ``pifbif run
   <name> <record> --no-auto-create-env`` now executes (skipped by preflight:
   env missing, run-time auto-create explicitly off to keep the suite
   offline) and the plugin is listed as installed -> ``pifbif plugins
   uninstall <name>`` removes the marker.

The install marker lives in the repo's plugin dir; a shared autouse fixture
(tests/conftest.py) removes leftover markers before every test and fakes
out all provisioning side effects (no git clones, conda envs or downloads),
so the suite never leaves state behind and never touches conda/network.
"""

from __future__ import annotations

import pytest

# isolated_dirs is a pytest fixture (imported for availability, not used as a
# value) — noqa so ruff's F401 doesn't strip the import.
from test_plugin import _gather_mocked, app, isolated_dirs, runner  # noqa: F401

from pifbif.config import Config
from pifbif.plugins import ExternalPlugin, default_registry
from pifbif.plugins.base import PluginKind
from pifbif.plugins.install import is_installed, uninstall_plugin

# The 14 opt-in plugins + the 2 default P8 predictors.
OPTIONAL_PLUGIN_NAMES = (
    "apoplastp", "caretta", "chimerax", "deeptmhmm", "effectorp", "emboss",
    "frustratometer", "fungismash", "getarea", "jackhmmer", "surfmap",
    "targetp", "taxonkit", "tmbed",
)
DEFAULT_PREDICTOR_NAMES = ("deeplloc2", "signalp6")
ALL_INSTALLABLE_NAMES = DEFAULT_PREDICTOR_NAMES + OPTIONAL_PLUGIN_NAMES


def _installed_column(name: str, output: str) -> str:
    for line in output.splitlines():
        parts = line.split()
        if parts and parts[0] == name:
            return parts[4]
    raise AssertionError(f"{name!r} not in plugins list:\n{output}")


@pytest.mark.parametrize("name", ALL_INSTALLABLE_NAMES)
def test_plugin_manifest(name):
    reg = default_registry(Config.load())
    p = reg.get(name)
    assert isinstance(p, ExternalPlugin)
    assert p.is_external
    assert p.conda_env == name
    assert p.command
    assert p.plugin_dir is not None and (p.plugin_dir / "plugin.yaml").exists()
    m = p.manifest()
    assert m.kind in (PluginKind.HEAVY, PluginKind.ANALYSIS)
    assert m.install is not None and m.install.size_gb > 0
    assert p.default is (name in DEFAULT_PREDICTOR_NAMES)
    assert not is_installed(p)  # nothing is installed out of the box


@pytest.mark.parametrize("name", ALL_INSTALLABLE_NAMES)
def test_plugin_install_lifecycle(name, isolated_dirs, monkeypatch):
    _gather_mocked(monkeypatch)  # cached record P00533 for `run`
    p = default_registry(Config.load()).get(name)
    assert p is not None

    try:
        # 1. listed, not installed
        res = runner.invoke(app, ["plugins", "list"])
        assert res.exit_code == 0
        assert _installed_column(name, res.output) == "no"

        # 2. run refused before install (CLI flag not available yet)
        res = runner.invoke(app, ["run", name, "P00533"])
        assert res.exit_code == 1
        assert "not installed" in res.output

        # 3. install (marker only; no conda env is created in tests)
        res = runner.invoke(app, ["plugins", "install", name])
        assert res.exit_code == 0, res.output
        assert is_installed(p)

        # 4. CLI flag now available: run executes (skipped: no conda env;
        #    --no-auto-create-env keeps the offline guarantee — without it the
        #    env check would trigger run-time auto-creation for conda/manual
        #    specs and the run would proceed to the missing command)
        res = runner.invoke(app, ["run", name, "P00533", "--no-auto-create-env"])
        assert res.exit_code == 0, res.output
        assert f"{name}: skipped" in res.output

        # 5. listed as installed
        res = runner.invoke(app, ["plugins", "list"])
        assert _installed_column(name, res.output) == "yes"

        # 6. uninstall removes the marker
        res = runner.invoke(app, ["plugins", "uninstall", name])
        assert res.exit_code == 0
        assert not is_installed(p)
    finally:
        uninstall_plugin(p)  # safety net: never leave a marker behind
