"""Offline tests for the install module (``pifbif/plugins/install.py``).

All provisioning side effects are faked by the shared autouse fixture in
tests/conftest.py (no git clones, conda envs or network). The download flow
uses a local ``file://`` tarball so the real fetch/extract/copy path runs
offline. Every test builds a real ``ExternalPlugin`` with a manifest created
in Python (no YAML files written).
"""

from __future__ import annotations

import shutil
import stat
import tarfile
import zipfile
from pathlib import Path
from urllib.parse import urlparse

# isolated_dirs is a pytest fixture (imported for availability, not used as a
# value) — noqa so ruff's F401 doesn't strip the import.
from test_plugin import EXTERNAL_PLUGIN_NAMES, isolated_dirs, runner  # noqa: F401

import pifbif.plugins.install as install_mod
from pifbif.cli import app
from pifbif.config import Config
from pifbif.plugins import ExternalPlugin, default_registry
from pifbif.plugins.base import InstallSpec, PluginKind, PluginManifest
from pifbif.plugins.install import (
    ensure_plugin_env,
    install_plugin,
    is_installed,
    read_marker,
    uninstall_plugin,
)

_PLUGINS_ROOT = Path(__file__).resolve().parent.parent / "pifbif" / "plugins"

# the real _run, captured before the autouse fixture patches it out —
# used by the tests that exercise the actual subprocess execution
_REAL_RUN = install_mod._run


def make_plugin(tmp_path: Path, name: str, install: InstallSpec) -> ExternalPlugin:
    """A real ExternalPlugin with a manifest built in Python (no YAML)."""
    plugin_dir = tmp_path / "plugins" / name
    plugin_dir.mkdir(parents=True, exist_ok=True)
    manifest = PluginManifest(
        name=name,
        version="1.0.0",
        kind=PluginKind.ANALYSIS,
        description=f"test plugin {name}",
        conda_env=name,
        command=name,
        default=False,
        install=install,
    )
    return ExternalPlugin(manifest, plugin_dir)


# ---------------------------------------------------------------------------
# git flow
# ---------------------------------------------------------------------------

def test_git_flow_with_env_file(tmp_path, isolated_dirs):
    plugin = make_plugin(
        tmp_path,
        "gtool",
        InstallSpec(type="git", url="https://example.com/gtool.git",
                    env_file="environment.yml", size_gb=0.5),
    )
    (plugin.plugin_dir / "environment.yml").write_text("name: gtool\n")
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "cloned https://example.com/gtool.git" in joined
    assert "created conda env 'gtool' from" in joined
    marker = read_marker(plugin)
    assert marker is not None
    assert marker["install_type"] == "git"
    assert marker["url"] == "https://example.com/gtool.git"
    assert is_installed(plugin)


def test_git_flow_no_env_file_pip_install(tmp_path, isolated_dirs):
    plugin = make_plugin(
        tmp_path,
        "gtool2",
        InstallSpec(type="git", url="https://example.com/gtool2.git", size_gb=0.5),
    )
    # pre-existing clone (fake _run never creates one) with a python package
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "pyproject.toml").write_text("[project]\nname = 'gtool2'\n")
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "clone already present" in joined
    assert "created minimal conda env 'gtool2' (python 3.11, no env_file)" in joined
    assert "pip install -e <clone> completed" in joined


def test_git_clone_failure_still_writes_marker(tmp_path, isolated_dirs, monkeypatch):
    plugin = make_plugin(
        tmp_path,
        "gtool3",
        InstallSpec(type="git", url="https://example.com/bad.git", size_gb=0.5),
    )

    def failing_run(cmd, notes, ctx=None, timeout=3600):
        notes.append("running: " + " ".join(cmd))
        return False

    monkeypatch.setattr(install_mod, "_run", failing_run)
    ok, notes = install_plugin(plugin, Config.load())
    assert ok  # provisioning is best-effort; the install still succeeds
    assert "git clone failed; env provisioning skipped" in "\n".join(notes)
    marker = read_marker(plugin)
    assert marker is not None and marker["install_type"] == "git"
    assert is_installed(plugin)


def test_git_flow_packages_and_setup(tmp_path, isolated_dirs, monkeypatch):
    # git type with declared packages + setup: the packages are installed
    # into the env (not just the conda flow) and the setup command runs in
    # the source root under the env (conda run branch).
    plugin = make_plugin(
        tmp_path,
        "gtool4",
        InstallSpec(type="git", url="https://example.com/gtool4.git",
                    packages=["openjdk", "unzip"], channels=["conda-forge"],
                    setup="unzip -q -o weka.zip", size_gb=0.5),
    )
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "weka.zip").write_bytes(b"")
    # pretend the env exists so setup takes the conda-run branch
    monkeypatch.setattr(install_mod, "conda_env_exists", lambda env: env == "gtool4")
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "conda env 'gtool4' already present" in joined
    assert "running: conda install -n gtool4 -y -c conda-forge openjdk unzip" in joined
    assert "installed openjdk, unzip into 'gtool4'" in joined
    assert "running: conda run -n gtool4 sh -c unzip -q -o weka.zip" in joined
    assert "setup completed in" in joined


# ---------------------------------------------------------------------------
# conda flow
# ---------------------------------------------------------------------------

def test_conda_flow_with_packages(tmp_path, isolated_dirs):
    plugin = make_plugin(
        tmp_path,
        "ctool",
        InstallSpec(type="conda", packages=["ctool"],
                    channels=["bioconda", "conda-forge"], size_gb=1.0),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "running: conda create -n ctool -c bioconda -c conda-forge ctool" in joined
    assert "created conda env 'ctool' with ctool" in joined
    marker = read_marker(plugin)
    assert marker is not None and marker["install_type"] == "conda"


def test_conda_flow_no_spec_marker_only(tmp_path, isolated_dirs):
    plugin = make_plugin(tmp_path, "ctool2", InstallSpec(type="conda", size_gb=0.1))
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    assert "no packages, env_file, url or pip declared; marker only" in "\n".join(notes)
    assert is_installed(plugin)


def test_conda_flow_env_file_with_git_url(tmp_path, isolated_dirs):
    # conda type with env_file + git url (the BOLTZ2 case): the env is
    # created from the env file, then the repo is cloned and pip install
    # -e'd into the env so the tool's CLI exists in the env.
    plugin = make_plugin(
        tmp_path,
        "ctool3",
        InstallSpec(type="conda", url="https://example.com/ctool3.git", ref="main",
                    env_file="environment.yaml", size_gb=1.0),
    )
    (plugin.plugin_dir / "environment.yaml").write_text("name: ctool3\n")
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "pyproject.toml").write_text("[project]\nname = 'ctool3'\n")
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "running: conda env create -n ctool3 -f" in joined
    assert "clone already present" in joined
    assert "pip install -e <clone> completed" in joined
    marker = read_marker(plugin)
    assert marker is not None and marker["install_type"] == "conda"


def test_conda_flow_env_file_git_url_clone_failure(tmp_path, isolated_dirs, monkeypatch):
    # clone failure in the conda flow: the env was created, the source is
    # not installed, but the install still succeeds (best-effort).
    plugin = make_plugin(
        tmp_path,
        "ctool5",
        InstallSpec(type="conda", url="https://example.com/bad.git",
                    env_file="environment.yaml", size_gb=1.0),
    )
    (plugin.plugin_dir / "environment.yaml").write_text("name: ctool5\n")

    def failing_clone(cmd, notes, ctx=None, timeout=3600):
        if cmd[:2] == ["git", "clone"]:
            notes.append("running: " + " ".join(cmd))
            return False
        notes.append("running: " + " ".join(cmd))
        return True

    monkeypatch.setattr(install_mod, "_run", failing_clone)
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "created conda env 'ctool5' from" in joined
    assert "git clone failed; source not installed into env" in joined
    assert is_installed(plugin)


def test_conda_flow_packages_with_pip(tmp_path, isolated_dirs):
    # conda type with packages + pip requirements: env from packages, then
    # the pip requirements are installed into the env.
    plugin = make_plugin(
        tmp_path,
        "ctool4",
        InstallSpec(type="conda", packages=["ctool4-deps"], channels=["conda-forge"],
                    pip=["ctool4"], size_gb=1.0),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "running: conda create -n ctool4 -c conda-forge ctool4-deps" in joined
    assert "running: conda run -n ctool4 pip install ctool4" in joined
    assert "pip install ctool4 completed" in joined


# ---------------------------------------------------------------------------
# pip flow
# ---------------------------------------------------------------------------

def test_pip_flow_minimal_env(tmp_path, isolated_dirs):
    # pip type: minimal env created, pip requirements installed, no clone.
    plugin = make_plugin(
        tmp_path,
        "ptool2",
        InstallSpec(type="pip", pip=["ptool2"], python="3.11", size_gb=1.0),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "running: conda create -n ptool2 -c conda-forge python=3.11 pip" in joined
    assert "running: conda run -n ptool2 pip install ptool2" in joined
    assert "pip install ptool2 completed" in joined
    assert "git clone" not in joined
    marker = read_marker(plugin)
    assert marker is not None and marker["install_type"] == "pip"
    assert is_installed(plugin)


def test_pip_flow_with_packages(tmp_path, isolated_dirs):
    # pip type with conda packages: env from packages, then pip install.
    plugin = make_plugin(
        tmp_path,
        "ptool3",
        InstallSpec(type="pip", packages=["ptool3-deps"], channels=["conda-forge"],
                    pip=["ptool3"], size_gb=1.0),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "running: conda create -n ptool3 -c conda-forge ptool3-deps" in joined
    assert "running: conda run -n ptool3 pip install ptool3" in joined


def test_git_flow_pip_replaces_editable_install(tmp_path, isolated_dirs):
    # git type with declared pip requirements: the requirements are installed
    # instead of `pip install -e <clone>`.
    plugin = make_plugin(
        tmp_path,
        "gtool5",
        InstallSpec(type="git", url="https://example.com/gtool5.git",
                    pip=["gtool5"], size_gb=0.5),
    )
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "pyproject.toml").write_text("[project]\nname = 'gtool5'\n")
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "clone already present" in joined
    assert "pip install -e" not in joined
    assert "running: conda run -n gtool5 pip install gtool5" in joined
    assert "pip install gtool5 completed" in joined


def test_manual_flow_pip(tmp_path, isolated_dirs):
    # pip requirements are universal: the manual flow installs them into the
    # env after env creation.
    plugin = make_plugin(
        tmp_path,
        "mtool5",
        InstallSpec(type="manual", pip=["mtool5"], size_gb=0.1),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "created minimal conda env 'mtool5' (python 3.11)" in joined
    assert "running: conda run -n mtool5 pip install mtool5" in joined


def test_no_pip_declared_no_pip_install(tmp_path, isolated_dirs):
    # regression: without a pip declaration no pip install is attempted.
    plugin = make_plugin(
        tmp_path,
        "np",
        InstallSpec(type="conda", packages=["np"], size_gb=0.1),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    assert "pip install" not in "\n".join(notes)


def test_legacy_pip_package_key_ignored(tmp_path):
    # pip_package was removed in favour of the `pip` list: a stale manifest
    # key is dropped by pydantic and never breaks loading.
    y = tmp_path / "plugin.yaml"
    y.write_text("name: legacy\ninstall:\n  type: conda\n  pip_package: old\n")
    m = PluginManifest.load(y)
    assert m.install is not None
    assert m.install.pip == []


# ---------------------------------------------------------------------------
# download flow
# ---------------------------------------------------------------------------

def test_download_flow_file_url(tmp_path, isolated_dirs, monkeypatch):
    # build a local tarball containing a fake binary
    stage = tmp_path / "stage" / "dtool-1.0"
    (stage / "bin").mkdir(parents=True)
    (stage / "bin" / "dtool").write_text("#!/bin/sh\necho dtool\n")
    tarball = tmp_path / "dtool-1.0.tar.gz"
    with tarfile.open(tarball, "w:gz") as tf:
        tf.add(stage, arcname="dtool-1.0")

    plugin = make_plugin(
        tmp_path,
        "dtool",
        InstallSpec(type="download", url=tarball.as_uri(), binary="dtool", size_gb=0.1),
    )
    env_dir = tmp_path / "envs" / "dtool"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert f"using local archive: {tarball}" in joined
    assert "copied dtool ->" in joined
    target = env_dir / "bin" / "dtool"
    assert target.is_file()
    assert target.stat().st_mode & stat.S_IXUSR  # executable
    marker = read_marker(plugin)
    assert marker is not None and marker["install_type"] == "download"


def test_download_flow_raw_binary(tmp_path, isolated_dirs, monkeypatch):
    # A plain executable file (no archive suffix) must be found as-is, not
    # treated as an archive (regression: out-dir collided with the file).
    raw = tmp_path / "rawbin"
    raw.mkdir()
    (raw / "rbtool").write_text("#!/bin/sh\necho rbtool\n")

    plugin = make_plugin(
        tmp_path,
        "rbtool",
        InstallSpec(type="download", url=(raw / "rbtool").as_uri(),
                    binary="rbtool", size_gb=0.1),
    )
    env_dir = tmp_path / "envs" / "rbtool"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    def local_retrieve(url, dest):
        Path(dest).write_bytes(Path(urlparse(url).path).read_bytes())
        return str(dest), None

    monkeypatch.setattr(install_mod.urllib.request, "urlretrieve", local_retrieve)
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    assert "copied rbtool ->" in "\n".join(notes)
    target = env_dir / "bin" / "rbtool"
    assert target.is_file()
    assert target.stat().st_mode & stat.S_IXUSR


def test_download_failure_marker_only(tmp_path, isolated_dirs, monkeypatch):
    plugin = make_plugin(
        tmp_path,
        "dtool2",
        InstallSpec(type="download", url="https://example.com/nope.tar.gz",
                    binary="dtool2", size_gb=0.1),
    )

    def broken_urlretrieve(url, dest):
        raise OSError("network unreachable")

    monkeypatch.setattr(install_mod.urllib.request, "urlretrieve", broken_urlretrieve)
    ok, notes = install_plugin(plugin, Config.load())
    assert ok  # never fatal
    assert "download failed" in "\n".join(notes)
    assert is_installed(plugin)


def test_download_flow_pip_package(tmp_path, isolated_dirs):
    # A tarball whose top-level dir is a pip-installable package (no binary,
    # no entry): the package root is moved to source/ and pip install -e'd.
    pkg = tmp_path / "stage" / "ptool-1.0"
    (pkg / "ptool").mkdir(parents=True)
    (pkg / "setup.py").write_text("from setuptools import setup\nsetup(name='ptool')\n")
    (pkg / "ptool" / "__init__.py").write_text("")
    tarball = tmp_path / "ptool-1.0.tar.gz"
    with tarfile.open(tarball, "w:gz") as tf:
        tf.add(pkg, arcname="ptool-1.0")

    plugin = make_plugin(
        tmp_path,
        "ptool",
        InstallSpec(type="download", url=tarball.as_uri(), python="3.10", size_gb=0.1),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert f"using local archive: {tarball}" in joined
    src = plugin.plugin_dir / "source"
    assert (src / "setup.py").exists()
    assert "created minimal conda env 'ptool' (python 3.10)" in joined
    assert "pip install -e <source> completed" in joined
    assert is_installed(plugin)


def test_download_flow_entry_shim(tmp_path, isolated_dirs, monkeypatch):
    # A zip with a runnable script (no setup.py) plus __MACOSX junk: the
    # source is moved, the junk is skipped, and a shim is dropped in env bin/.
    stage = tmp_path / "stage"
    inner = stage / "Stool-1.0"
    inner.mkdir(parents=True)
    (inner / "run.py").write_text("print('stool')\n")
    (inner / "requirements.txt").write_text("numpy\n")
    junk = stage / "__MACOSX"
    junk.mkdir()
    (junk / "._Stool-1.0").write_bytes(b"\x00")
    zipball = tmp_path / "Stool-1.0.zip"
    with zipfile.ZipFile(zipball, "w") as zf:
        zf.write(inner / "run.py", arcname="Stool-1.0/run.py")
        zf.write(inner / "requirements.txt", arcname="Stool-1.0/requirements.txt")
        zf.write(junk / "._Stool-1.0", arcname="__MACOSX/._Stool-1.0")

    plugin = make_plugin(
        tmp_path,
        "stool",
        InstallSpec(type="download", url=zipball.as_uri(), entry="run.py", size_gb=0.1),
    )
    env_dir = tmp_path / "envs" / "stool"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    src = plugin.plugin_dir / "source"
    assert (src / "run.py").exists()
    assert not (src / "__MACOSX").exists()
    assert "created minimal conda env 'stool' (python 3.11)" in joined
    assert "pip install -r requirements.txt completed" in joined
    shim = env_dir / "bin" / "stool"
    assert shim.is_file()
    text = shim.read_text()
    assert f"cd {src}" in text
    assert "exec python run.py" in text
    assert shim.stat().st_mode & stat.S_IXUSR


def test_download_flow_setup_runs_in_source(tmp_path, isolated_dirs, monkeypatch):
    # setup is universal: in the download flow it runs in the source root
    # after provisioning (system sh here, since the fake env never exists).
    stage = tmp_path / "stage"
    inner = stage / "Stool-2.0"
    inner.mkdir(parents=True)
    (inner / "run.py").write_text("print('stool')\n")
    zipball = tmp_path / "Stool-2.0.zip"
    with zipfile.ZipFile(zipball, "w") as zf:
        zf.write(inner / "run.py", arcname="Stool-2.0/run.py")

    plugin = make_plugin(
        tmp_path,
        "stool2",
        InstallSpec(type="download", url=zipball.as_uri(), entry="run.py",
                    setup="echo ready", size_gb=0.1),
    )
    env_dir = tmp_path / "envs" / "stool2"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    src = plugin.plugin_dir / "source"
    assert (src / "run.py").exists()
    assert "running: sh -c echo ready" in joined
    assert "setup completed in" in joined


def test_download_flow_entry_env_file(tmp_path, isolated_dirs, monkeypatch):
    # entry flow with a declared env_file: the env is created from the file
    # and no requirements.txt install is attempted.
    stage = tmp_path / "stage"
    inner = stage / "Etool-1.0"
    inner.mkdir(parents=True)
    (inner / "run.py").write_text("print('etool')\n")
    zipball = tmp_path / "Etool-1.0.zip"
    with zipfile.ZipFile(zipball, "w") as zf:
        zf.write(inner / "run.py", arcname="Etool-1.0/run.py")

    plugin = make_plugin(
        tmp_path,
        "etool",
        InstallSpec(type="download", url=zipball.as_uri(), entry="run.py",
                    env_file="etool.yaml", size_gb=0.1),
    )
    (plugin.plugin_dir / "etool.yaml").write_text("name: etool\n")
    env_dir = tmp_path / "envs" / "etool"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "created conda env 'etool' from" in joined
    assert "pip install -r" not in joined
    shim = env_dir / "bin" / "etool"
    assert shim.is_file()


def test_download_flow_deb_app_bundle(tmp_path, isolated_dirs, monkeypatch):
    # A .deb app bundle (ChimeraX-style): dpkg-deb unpacks the payload, the
    # app root under usr/lib/<app> is moved to source/, and the shim execs
    # the bundled launcher directly (no python).
    deb = tmp_path / "atool_1.0_amd64.deb"
    deb.write_bytes(b"")
    # pre-create what dpkg-deb would produce (fake _run never shells out)
    out = tmp_path / "atool_1.0_amd64"
    app = out / "usr" / "lib" / "atool"
    (app / "bin").mkdir(parents=True)
    (app / "bin" / "atool").write_text("#!/bin/sh\necho atool\n")
    (app / "share").mkdir()
    (app / "share" / "app-marker").write_text("app root\n")
    (out / "usr" / "bin").mkdir(parents=True)
    (out / "usr" / "bin" / "atool").write_text("#!/bin/sh\nexec /usr/lib/atool/bin/atool \"$@\"\n")

    plugin = make_plugin(
        tmp_path,
        "atool",
        InstallSpec(type="download", url=deb.as_uri(), entry="bin/atool", size_gb=0.1),
    )
    env_dir = tmp_path / "envs" / "atool"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "running: dpkg-deb -x" in joined
    src = plugin.plugin_dir / "source"
    assert (src / "share" / "app-marker").exists()  # the app root moved, not usr/
    assert (src / "bin" / "atool").exists()
    assert not (src / "usr").exists()
    shim = env_dir / "bin" / "atool"
    assert shim.is_file()
    text = shim.read_text()
    assert f"cd {src}" in text
    assert 'exec bin/atool "$@"' in text
    assert "exec python" not in text
    marker = read_marker(plugin)
    assert marker is not None and marker["install_type"] == "download"


# ---------------------------------------------------------------------------
# manual flow
# ---------------------------------------------------------------------------

def test_manual_flow_env_and_notes(tmp_path, isolated_dirs):
    # Manual flow with no entry/binary: the env is still created (so
    # ``conda run -n <env>`` works) and the remaining steps are recorded.
    plugin = make_plugin(
        tmp_path,
        "mtool",
        InstallSpec(type="manual", url="https://example.com/mtool.html", size_gb=0.1),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    joined = "\n".join(notes)
    assert "created minimal conda env 'mtool' (python 3.11)" in joined
    assert "reference: https://example.com/mtool.html" in joined
    assert "manual install: remaining steps are up to the user" in joined
    marker = read_marker(plugin)
    assert marker is not None and marker["install_type"] == "manual"


def test_manual_flow_entry_shim(tmp_path, isolated_dirs, monkeypatch):
    # Manual flow with a declared entry: the env is created and a shim is
    # dropped in env bin/ pointing at source/<entry> (the user places the
    # code there themselves).
    plugin = make_plugin(
        tmp_path,
        "mtool2",
        InstallSpec(type="manual", entry="run.py", size_gb=0.1),
    )
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "run.py").write_text("print('mtool2')\n")
    env_dir = tmp_path / "envs" / "mtool2"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    shim = env_dir / "bin" / "mtool2"
    assert shim.is_file()
    text = shim.read_text()
    assert f"cd {src}" in text
    assert "exec python run.py" in text
    assert shim.stat().st_mode & stat.S_IXUSR


def test_manual_flow_binary(tmp_path, isolated_dirs, monkeypatch):
    # Manual flow with a declared binary present in source/: it is copied
    # into the env's bin/.
    plugin = make_plugin(
        tmp_path,
        "mtool3",
        InstallSpec(type="manual", binary="mtool3", size_gb=0.1),
    )
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "mtool3").write_text("#!/bin/sh\necho mtool3\n")
    env_dir = tmp_path / "envs" / "mtool3"
    (env_dir / "bin").mkdir(parents=True)
    monkeypatch.setattr(install_mod, "conda_env_path", lambda env: env_dir)

    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    assert "copied mtool3 ->" in "\n".join(notes)
    target = env_dir / "bin" / "mtool3"
    assert target.is_file()
    assert target.stat().st_mode & stat.S_IXUSR


def test_manual_flow_binary_missing(tmp_path, isolated_dirs):
    # Manual flow with a declared binary not yet in source/: a note tells
    # the user to place it there (no failure).
    plugin = make_plugin(
        tmp_path,
        "mtool4",
        InstallSpec(type="manual", binary="mtool4", size_gb=0.1),
    )
    ok, notes = install_plugin(plugin, Config.load())
    assert ok
    assert "binary 'mtool4' not found in" in "\n".join(notes)
    assert is_installed(plugin)


# ---------------------------------------------------------------------------
# reinstall / uninstall
# ---------------------------------------------------------------------------

def test_reinstall_is_idempotent(tmp_path, isolated_dirs):
    plugin = make_plugin(
        tmp_path,
        "rt",
        InstallSpec(type="git", url="https://example.com/rt.git", size_gb=0.5),
    )
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "README.md").write_text("x")  # non-empty -> "clone already present"
    ok1, _ = install_plugin(plugin, Config.load())
    ok2, notes2 = install_plugin(plugin, Config.load())
    assert ok1 and ok2
    assert "clone already present" in "\n".join(notes2)
    assert is_installed(plugin)
    assert read_marker(plugin) is not None


def test_uninstall_removes_marker(tmp_path, isolated_dirs):
    plugin = make_plugin(
        tmp_path,
        "ut",
        InstallSpec(type="conda", packages=["ut"], size_gb=0.1),
    )
    install_plugin(plugin, Config.load())
    assert is_installed(plugin)
    ok, _msg = uninstall_plugin(plugin)
    assert ok
    assert not is_installed(plugin)
    assert read_marker(plugin) is None


def test_uninstall_purge_removes_clone_and_downloads(tmp_path, isolated_dirs):
    config = Config.load()
    plugin = make_plugin(
        tmp_path,
        "pt",
        InstallSpec(type="git", url="https://example.com/pt.git", size_gb=0.5),
    )
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "README.md").write_text("x")
    (plugin.plugin_dir / "plugin.yaml").write_text("name: pt\n")
    dl = config.cache_dir / "downloads" / "pt"
    dl.mkdir(parents=True)
    (dl / "archive.tar.gz").write_bytes(b"")

    install_plugin(plugin, config)
    ok, msg = uninstall_plugin(plugin, purge=True, config=config)
    assert ok
    assert not src.exists()
    assert not dl.exists()
    assert (plugin.plugin_dir / "plugin.yaml").exists()  # never touched by purge
    assert "clone removed" in msg
    assert "downloads removed" in msg


def test_uninstall_env_only_removes_env(tmp_path, isolated_dirs, monkeypatch):
    # env-only install state (no marker, env present): uninstall removes the
    # env so is_installed becomes False (the effectorp case).
    plugin = make_plugin(
        tmp_path,
        "ue",
        InstallSpec(type="conda", packages=["ue"], size_gb=0.1),
    )
    state = {"exists": True}
    monkeypatch.setattr(
        install_mod, "conda_env_exists",
        lambda env: state["exists"] if env == "ue" else False,
    )

    def removing_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        notes.append("running: " + " ".join(cmd))
        if cmd[:2] == ["conda", "env"] and "remove" in cmd:
            state["exists"] = False
        return True

    monkeypatch.setattr(install_mod, "_run", removing_run)
    assert is_installed(plugin)
    ok, msg = uninstall_plugin(plugin)
    assert ok
    assert not is_installed(plugin)
    assert "conda env removed" in msg
    assert "clone/downloads left in place" in msg


def test_uninstall_not_installed(tmp_path, isolated_dirs):
    # neither marker nor env (nor artifacts): nothing to remove
    plugin = make_plugin(
        tmp_path,
        "un2",
        InstallSpec(type="conda", packages=["un2"], size_gb=0.1),
    )
    ok, msg = uninstall_plugin(plugin)
    assert not ok
    assert msg == "not installed"


def test_uninstall_purge_cleans_leftover_source(tmp_path, isolated_dirs):
    # not installed (no marker, no env), but a leftover clone exists:
    # --purge still cleans it up
    config = Config.load()
    plugin = make_plugin(
        tmp_path,
        "ps",
        InstallSpec(type="git", url="https://example.com/ps.git", size_gb=0.5),
    )
    src = plugin.plugin_dir / "source"
    src.mkdir(parents=True)
    (src / "README.md").write_text("x")
    ok, msg = uninstall_plugin(plugin, purge=True, config=config)
    assert ok
    assert not src.exists()
    assert "clone removed" in msg


# ---------------------------------------------------------------------------
# _run: streaming + capture logging
# ---------------------------------------------------------------------------

def test_run_capture_writes_log(tmp_path, monkeypatch):
    # capture mode: the full output is appended to the log file
    monkeypatch.setattr(install_mod, "_run", _REAL_RUN)
    notes: list[str] = []
    log = tmp_path / "logs" / "x.log"
    ctx = install_mod._RunCtx(stream=False, log=log)
    assert install_mod._run(["echo", "hello"], notes, ctx)
    assert notes == ["running: echo hello"]
    text = log.read_text()
    assert "$ echo hello" in text
    assert "hello" in text


def test_run_capture_failure_keeps_tail_and_logs(tmp_path, monkeypatch):
    # capture mode failure: notes keep the stderr tail, the log keeps it all
    monkeypatch.setattr(install_mod, "_run", _REAL_RUN)
    notes: list[str] = []
    log = tmp_path / "logs" / "x.log"
    ctx = install_mod._RunCtx(stream=False, log=log)
    assert not install_mod._run(["sh", "-c", "echo boom >&2; exit 3"], notes, ctx)
    assert any("command failed (rc=3)" in n and "boom" in n for n in notes)
    assert "boom" in log.read_text()


def test_run_stream_executes_and_notes(tmp_path, monkeypatch, capfd):
    # stream mode: a $ header is printed and the child's output goes
    # straight to the terminal (captured here at fd level)
    monkeypatch.setattr(install_mod, "_run", _REAL_RUN)
    notes: list[str] = []
    ctx = install_mod._RunCtx(stream=True)
    assert install_mod._run(["echo", "hello"], notes, ctx)
    assert notes == ["running: echo hello"]
    out = capfd.readouterr().out
    assert "$ echo hello" in out
    assert "hello" in out


def test_run_stream_failure_notes_rc(tmp_path, monkeypatch):
    # stream mode failure: no output capture, but the rc is noted
    monkeypatch.setattr(install_mod, "_run", _REAL_RUN)
    notes: list[str] = []
    ctx = install_mod._RunCtx(stream=True)
    assert not install_mod._run(["sh", "-c", "exit 3"], notes, ctx)
    assert any("command failed (rc=3)" in n for n in notes)


def test_install_plugin_stream_threads_ctx(tmp_path, isolated_dirs, monkeypatch):
    # stream=True: the ctx carries stream=True and no log path
    plugin = make_plugin(
        tmp_path, "st", InstallSpec(type="pip", pip=["st"], size_gb=0.1)
    )
    seen = {}

    def spy_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        seen["ctx"] = ctx
        notes.append("running: " + " ".join(cmd))
        return True

    monkeypatch.setattr(install_mod, "_run", spy_run)
    ok, _ = install_plugin(plugin, Config.load(), stream=True)
    assert ok
    assert seen["ctx"] is not None
    assert seen["ctx"].stream is True
    assert seen["ctx"].log is None


def test_install_plugin_capture_log_path(tmp_path, isolated_dirs, monkeypatch):
    # capture mode (default): the ctx carries a log path under cache/logs/
    # and the marker records it
    plugin = make_plugin(
        tmp_path, "lg", InstallSpec(type="pip", pip=["lg"], size_gb=0.1)
    )
    seen = {}

    def spy_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        seen["ctx"] = ctx
        notes.append("running: " + " ".join(cmd))
        return True

    monkeypatch.setattr(install_mod, "_run", spy_run)
    ok, _ = install_plugin(plugin, Config.load())
    assert ok
    assert seen["ctx"].stream is False
    assert seen["ctx"].log is not None
    assert seen["ctx"].log.parent == Config.load().cache_dir / "logs"
    assert seen["ctx"].log.name.startswith("lg-")
    marker = read_marker(plugin)
    assert marker is not None
    assert marker.get("log") == str(seen["ctx"].log)


# ---------------------------------------------------------------------------
# scaffold (CLI `plugins new`)
# ---------------------------------------------------------------------------

def test_plugins_new_scaffold(isolated_dirs):
    plugin_dir = _PLUGINS_ROOT / "scaffold_test"
    try:
        res = runner.invoke(app, ["plugins", "new", "scaffold_test"])
        assert res.exit_code == 0, res.output
        manifest = plugin_dir / "plugin.yaml"
        assert manifest.exists()
        text = manifest.read_text()
        assert "name: scaffold_test" in text
        assert "__NAME__" not in text
        # the registry picks the new plugin up immediately
        reg = default_registry(Config.load())
        assert isinstance(reg.get("scaffold_test"), ExternalPlugin)
    finally:
        shutil.rmtree(plugin_dir, ignore_errors=True)


def test_plugins_new_rejects_bad_names(isolated_dirs):
    res = runner.invoke(app, ["plugins", "new", "BadName"])
    assert res.exit_code == 1
    assert "invalid plugin name" in res.output
    res = runner.invoke(app, ["plugins", "new", "deeptmhmm"])
    assert res.exit_code == 1
    assert "already exists" in res.output


# ---------------------------------------------------------------------------
# standardization: all 20 manifests carry a real install source
# ---------------------------------------------------------------------------

def test_all_manifests_are_standardized(isolated_dirs):
    reg = default_registry(Config.load())
    for name in EXTERNAL_PLUGIN_NAMES:
        p = reg.get(name)
        assert p is not None, f"{name} not discovered"
        m = p.manifest()
        assert m.install is not None, f"{name} has no install spec"
        assert m.install.type in ("git", "conda", "download", "manual", "pip"), name
        assert m.install.url or m.install.packages or m.install.pip, (
            f"{name} has no install source (url, packages or pip)"
        )
        assert m.install.size_gb > 0, name


# ---------------------------------------------------------------------------
# ensure_plugin_env: run-time env auto-create (P2) — env-only scope
# ---------------------------------------------------------------------------

def _recording_run(monkeypatch, ok: bool = True) -> list[list[str]]:
    """Replace the faked ``_run`` with a recorder; return the command log."""
    cmds: list[list[str]] = []

    def fake_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        cmds.append(list(cmd))
        notes.append("running: " + " ".join(cmd))
        return ok

    monkeypatch.setattr(install_mod, "_run", fake_run)
    return cmds


def test_ensure_plugin_env_refuses_source_provisioning(tmp_path, isolated_dirs):
    """git/download types and conda+git-url specs need `plugins install`."""
    for name, spec in (
        ("scope_git", InstallSpec(type="git", url="https://example.com/g.git")),
        ("scope_dl", InstallSpec(type="download", url="https://example.com/x.tgz")),
        ("scope_boltz", InstallSpec(type="conda", url="https://example.com/boltz.git")),
    ):
        plugin = make_plugin(tmp_path, name, spec)
        ok, notes = ensure_plugin_env(plugin)
        assert ok is False, name
        assert f"pifbif plugins install {name}" in notes[0], name


def test_ensure_plugin_env_conda_packages(tmp_path, isolated_dirs, monkeypatch):
    cmds = _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "cpack", InstallSpec(
        type="conda", packages=["seqkit", "openjdk"],
        channels=["bioconda", "conda-forge"],
    ))
    ok, notes = ensure_plugin_env(plugin)
    assert ok
    assert ["conda", "create", "-n", "cpack", "-c", "bioconda", "-c", "conda-forge",
            "seqkit", "openjdk"] in cmds
    assert any("created conda env 'cpack'" in n for n in notes)
    assert read_marker(plugin) is None  # env-only: no install marker written


def test_ensure_plugin_env_env_file(tmp_path, isolated_dirs, monkeypatch):
    cmds = _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "cfile", InstallSpec(
        type="conda", env_file="environment.yml",
    ))
    (plugin.plugin_dir / "environment.yml").write_text("name: cfile\n")
    ok, notes = ensure_plugin_env(plugin)
    assert ok
    assert ["conda", "env", "create", "-n", "cfile", "-f",
            str(plugin.plugin_dir / "environment.yml")] in cmds
    assert any("created conda env 'cfile' from" in n for n in notes)


def test_ensure_plugin_env_env_file_missing(tmp_path, isolated_dirs, monkeypatch):
    _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "cmiss", InstallSpec(type="conda", env_file="nope.yml"))
    ok, notes = ensure_plugin_env(plugin)
    assert ok is False
    assert any("env file 'nope.yml' not found" in n for n in notes)


def test_ensure_plugin_env_minimal_python(tmp_path, isolated_dirs, monkeypatch):
    cmds = _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "cmin", InstallSpec(type="conda", python="3.12"))
    ok, _ = ensure_plugin_env(plugin)
    assert ok
    assert ["conda", "create", "-n", "cmin", "-c", "conda-forge", "python=3.12", "pip"] in cmds


def test_ensure_plugin_env_pip_type(tmp_path, isolated_dirs, monkeypatch):
    cmds = _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "cpip", InstallSpec(
        type="pip", python="3.10", pip=["haddock3"],
    ))
    ok, notes = ensure_plugin_env(plugin)
    assert ok
    assert ["conda", "create", "-n", "cpip", "-c", "conda-forge", "python=3.10", "pip"] in cmds
    assert ["conda", "run", "-n", "cpip", "pip", "install", "haddock3"] in cmds
    assert any("pip install haddock3 completed" in n for n in notes)


def test_ensure_plugin_env_existing_env_gets_packages(tmp_path, isolated_dirs, monkeypatch):
    monkeypatch.setattr(install_mod, "conda_env_exists", lambda env: True)
    cmds = _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "cex", InstallSpec(type="conda", packages=["pkg"]))
    ok, notes = ensure_plugin_env(plugin)
    assert ok
    assert any("already present" in n for n in notes)
    assert ["conda", "install", "-n", "cex", "-y", "pkg"] in cmds
    assert not any(c[:2] == ["conda", "create"] for c in cmds)


def test_ensure_plugin_env_env_name_override(tmp_path, isolated_dirs, monkeypatch):
    cmds = _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "covr", InstallSpec(type="conda"))
    ok, _ = ensure_plugin_env(plugin, "custom_env")
    assert ok
    assert any(c[:4] == ["conda", "create", "-n", "custom_env"] for c in cmds)


def test_ensure_plugin_env_manual_notes_remaining_steps(tmp_path, isolated_dirs, monkeypatch):
    _recording_run(monkeypatch)
    plugin = make_plugin(tmp_path, "cman", InstallSpec(type="manual"))
    ok, notes = ensure_plugin_env(plugin)
    assert ok
    assert any("manual plugin: env created" in n for n in notes)


def test_ensure_plugin_env_log_capture(tmp_path, isolated_dirs, monkeypatch):
    """ctx.log receives the captured command output (the runner passes a log path)."""
    def fake_run(cmd, notes, ctx=None, timeout=3600, cwd=None):
        install_mod._append_log(ctx.log, cmd, "fake output\n", None)
        return True

    monkeypatch.setattr(install_mod, "_run", fake_run)
    plugin = make_plugin(tmp_path, "clog", InstallSpec(type="conda"))
    log = tmp_path / "autoenv.log"
    ok, _ = ensure_plugin_env(plugin, log_path=log)
    assert ok
    text = log.read_text()
    assert "$ conda create -n clog" in text
    assert "fake output" in text
