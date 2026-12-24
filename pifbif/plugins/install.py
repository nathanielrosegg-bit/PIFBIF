"""Plugin install management: provisioning + installed-state tracking.

An external plugin is *installed* when a marker file exists in its plugin
directory (``plugin_dir/installed.json``) or its conda env exists. The marker is
the source of truth for the CLI and tests; conda-env creation, git clones and
downloads are best-effort provisioning steps recorded in the marker
(AGENTS.md: conda-only, temp files only under ``cache/``).

Provisioning by install type (see ``InstallSpec``):
* ``git``      — clone ``url`` into ``plugin_dir/source``, create the conda env
                 from ``env_file`` (plugin dir, then clone) or a minimal python
                 env, install declared ``packages`` into it, then ``pip
                 install -e`` the clone when it is a python package, or drop
                 an ``entry`` shim in the env's ``bin/`` when the repo is
                 script-based, or copy a ``binary`` into the env's ``bin/``
                 when the repo ships a precompiled executable. Large LFS
                 objects are fetched best-effort after the clone.
* ``conda``    — ``conda create -n <env> -c <channels> <packages>`` (or from
                 ``env_file`` when no packages are declared). When a git
                 ``url`` is also declared, the repo is cloned into
                 ``plugin_dir/source`` and installed into the env
                 (``pip_package`` / ``pip install -e`` / ``entry`` shim /
                 ``binary`` copy) — the env file carries the runtime stack
                 and the repo carries the tool itself (e.g. BOLTZ2).
* ``download`` — fetch ``url`` into ``cache/downloads/<name>`` (a local
                  ``file://`` or plain path is used as-is), extract the
                  archive (``.deb`` payloads are unpacked with ``dpkg-deb``;
                  ``__MACOSX`` junk is skipped), then:
                  - ``binary`` declared: create an empty conda env and copy
                    the binary into its ``bin/``;
                  - ``entry`` declared: move the source into
                    ``plugin_dir/source`` and drop a ``<name>`` shim in the
                    env's ``bin/`` that runs ``<entry>`` from there (under
                    the env's python when it is a ``.py`` script, directly
                    otherwise, e.g. a self-contained app launcher);
                  - a ``setup.py`` / ``pyproject.toml`` root is found: move it
                    into ``plugin_dir/source`` and ``pip install -e`` it;
                  - a ``requirements.txt`` is found: ``pip install -r`` it.
* ``pip``      — create the conda env from ``packages`` / ``env_file`` / a
                 minimal python env, then ``pip install`` the declared
                 ``pip`` requirements into it — no source download (e.g.
                 ``haddock3`` from PyPI).
* ``manual``   — the user provisions the artifact (e.g. into ``plugin_dir/source``); we create
                  the env, expose a declared ``entry`` shim or ``binary`` when
                  present, and record the remaining steps.

``packages``/``channels`` are honoured in every env-creation path (git,
conda, download, manual, pip), as are declared ``pip`` requirements
(installed into the env after provisioning, for every type), and a declared
``setup`` shell command is run in ``plugin_dir/source`` after provisioning
(under the plugin's conda env when it exists, else with the system ``sh``)
— e.g. to unpack a bundled archive.

Provisioning commands run through ``_run`` under a ``_RunCtx``: with
``stream=True`` the child inherits the terminal, so native progress output
(pip download bars, conda spinners, git clone percentages) renders live and
a ``$ <cmd>`` header is printed per command; otherwise output is captured
and appended to ``cache/logs/<name>-<timestamp>.log`` (the path is recorded
in the marker as ``log``).

Note the distinct state checks:
* ``is_installed`` (marker / env) — gates the CLI (``plugins list`` status,
  ``run`` availability).
* ``PluginRunner.preflight`` (real conda env + GPU + disk) — gates actual
  execution; a marker-only plugin still runs as ``skipped`` until its env exists.
* ``uninstall_plugin`` — removes everything that makes ``is_installed`` true
  (marker and/or conda env); ``purge`` additionally removes the clone
  (``plugin_dir/source``) and ``cache/downloads/<name>``. ``plugin.yaml`` is
  never touched, so a purged plugin can always be reinstalled from its
  manifest alone.
"""

from __future__ import annotations

import json
import logging
import shutil
import subprocess
import tarfile
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from pifbif.config import Config
from pifbif.plugins.base import BasePlugin, InstallSpec
from pifbif.runner import conda_env_exists

log = logging.getLogger("pifbif.install")

MARKER_NAME = "installed.json"
_DOWNLOAD_SUFFIXES = (".tar.gz", ".tar.bz2", ".tar.xz", ".tgz", ".tar", ".zip", ".deb")


def marker_path(plugin: BasePlugin) -> Path | None:
    if plugin.plugin_dir is None:
        return None
    return plugin.plugin_dir / MARKER_NAME


def is_installed(plugin: BasePlugin, config: Config | None = None) -> bool:
    """In-process plugins are always installed; external ones need a marker or env.

    ``config`` (optional) enables the per-machine ``conda_env`` override from
    ``.pifbif.yaml`` when probing for the env.
    """
    if not plugin.is_external:
        return True
    mp = marker_path(plugin)
    if mp is not None and mp.exists():
        return True
    env = plugin.conda_env
    if config is not None:
        env = config.conda_env_override(plugin.name) or env
    return conda_env_exists(env)


def read_marker(plugin: BasePlugin) -> dict | None:
    mp = marker_path(plugin)
    if mp is None or not mp.exists():
        return None
    try:
        return json.loads(mp.read_text())
    except (json.JSONDecodeError, OSError):
        return None


def write_marker(plugin: BasePlugin, marker: dict) -> Path | None:
    mp = marker_path(plugin)
    if mp is None:
        return None
    mp.write_text(json.dumps(marker, indent=2))
    return mp


def conda_env_path(env: str) -> Path | None:
    """Resolve a conda env name to its directory via ``conda env list``."""
    try:
        proc = subprocess.run(
            ["conda", "env", "list"], capture_output=True, text=True, timeout=60
        )
    except (subprocess.SubprocessError, OSError, FileNotFoundError):
        return None
    for line in (proc.stdout or "").splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == env:
            return Path(parts[1])
    return None


@dataclass
class _RunCtx:
    """How ``_run`` executes commands for one install run.

    ``stream``: the child inherits the terminal, so native progress output
    (pip download bars, conda spinners, git clone percentages) renders
    live; a ``$ <cmd>`` header line is printed before each command.
    ``log``: in capture mode, each command's full output is appended to
    this file (created lazily, only when a command actually runs).
    """

    stream: bool = False
    log: Path | None = None


def _append_log(log: Path | None, cmd: list[str], out: str | None, err: str | None) -> None:
    """Append one command's captured output to the install log, if any."""
    if log is None:
        return
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as fh:
        fh.write("$ " + " ".join(cmd) + "\n")
        if out:
            fh.write(out if out.endswith("\n") else out + "\n")
        if err:
            fh.write(err if err.endswith("\n") else err + "\n")


def _run(
    cmd: list[str],
    notes: list[str],
    ctx: _RunCtx | None = None,
    timeout: int = 3600,
    cwd: Path | None = None,
) -> bool:
    """Run a command, recording the outcome in ``notes``; never raises.

    With ``ctx.stream`` the child inherits the terminal (native progress
    bars render live and no output is captured); otherwise output is
    captured and appended to ``ctx.log`` when one is set.
    """
    ctx = ctx or _RunCtx()
    notes.append("running: " + " ".join(cmd))
    if ctx.stream:
        print("$ " + " ".join(cmd), flush=True)
        try:
            proc = subprocess.run(cmd, timeout=timeout, cwd=cwd)
        except FileNotFoundError as exc:
            notes.append(f"command not found: {exc}")
            return False
        except subprocess.TimeoutExpired:
            notes.append("command timed out")
            return False
        except (subprocess.SubprocessError, OSError) as exc:
            notes.append(f"command failed ({exc})")
            return False
        if proc.returncode != 0:
            notes.append(f"command failed (rc={proc.returncode})")
            return False
        return True
    try:
        proc = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout, cwd=cwd
        )
    except FileNotFoundError as exc:
        notes.append(f"command not found: {exc}")
        return False
    except subprocess.TimeoutExpired as exc:
        _append_log(ctx.log, cmd, exc.stdout, exc.stderr)
        notes.append("command timed out")
        return False
    except (subprocess.SubprocessError, OSError) as exc:
        notes.append(f"command failed ({exc})")
        return False
    _append_log(ctx.log, cmd, proc.stdout, proc.stderr)
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-3:]
        notes.append(f"command failed (rc={proc.returncode}): {' | '.join(tail)}")
        return False
    return True


def _create_env(plugin: BasePlugin, notes: list[str], ctx: _RunCtx) -> bool:
    """Create the plugin's conda env (empty) if it does not exist."""
    if conda_env_exists(plugin.conda_env):
        notes.append(f"conda env '{plugin.conda_env}' already present")
        return True
    ok = _run(
        ["conda", "env", "create", "-n", plugin.conda_env, "--no-default-packages"],
        notes,
        ctx,
    )
    notes.append(
        f"created conda env '{plugin.conda_env}'"
        if ok
        else f"conda env create failed for '{plugin.conda_env}'"
    )
    return ok


def _install_packages(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx,
    env_name: str | None = None,
) -> None:
    """Install declared conda ``packages`` into the plugin env (best-effort).

    Called after every env-creation path so ``packages``/``channels`` work
    for all install types, not just ``conda`` (e.g. ``openjdk`` for a JVM
    tool installed from a git repo). Idempotent: a no-op when the packages
    are already present. ``env_name`` overrides the manifest env (the
    runner's per-machine ``plugins.<name>.conda_env`` override).
    """
    if not spec.packages:
        return
    env = env_name or plugin.conda_env
    cmd = ["conda", "install", "-n", env, "-y"]
    for ch in spec.channels:
        cmd += ["-c", ch]
    cmd += list(spec.packages)
    ok = _run(cmd, notes, ctx)
    notes.append(
        f"installed {', '.join(spec.packages)} into '{env}'"
        if ok
        else f"conda install of {', '.join(spec.packages)} into '{env}' failed"
    )


def _install_pip(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx,
    env_name: str | None = None,
) -> None:
    """Install declared pip requirements into the plugin env (best-effort).

    Called after every env-creation path so ``pip`` works for all install
    types (e.g. ``haddock3`` from PyPI). Idempotent: pip is a no-op when the
    requirements are already satisfied. ``env_name`` overrides the manifest
    env (the runner's per-machine ``plugins.<name>.conda_env`` override).
    """
    if not spec.pip:
        return
    env = env_name or plugin.conda_env
    cmd = ["conda", "run", "-n", env, "pip", "install", *spec.pip]
    ok = _run(cmd, notes, ctx, timeout=7200)
    notes.append(
        f"pip install {' '.join(spec.pip)} completed"
        if ok
        else f"pip install {' '.join(spec.pip)} failed"
    )


def _clone_source(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx
) -> Path | None:
    """Clone ``spec.url`` (honouring ``spec.ref``) into ``plugin_dir/source``.

    Best-effort: returns the source dir on success, ``None`` when the clone
    failed. An existing non-empty clone is kept as-is (reinstall is
    idempotent). Large LFS objects are fetched best-effort afterwards (repos
    that ship large binaries via git-lfs, e.g. TargetP 2.0, need the real
    objects, not the pointer files).
    """
    src = plugin.plugin_dir / "source"
    if src.exists() and any(src.iterdir()):
        notes.append(f"clone already present: {src}")
        return src
    cmd = ["git", "clone", "--depth", "1"]
    if spec.ref:
        cmd += ["--branch", spec.ref]
    cmd += [spec.url or "", str(src)]
    if not _run(cmd, notes, ctx):
        return None
    notes.append(f"cloned {spec.url} -> {src}")
    if _run(["git", "-C", str(src), "lfs", "pull"], notes, ctx):
        notes.append("git lfs pull completed")
    else:
        notes.append("git lfs pull failed (no LFS objects, or git-lfs missing)")
    return src


def _install_source(
    plugin: BasePlugin, spec: InstallSpec, src: Path, notes: list[str], ctx: _RunCtx
) -> None:
    """Install a cloned source tree into the plugin's conda env.

    Declared ``pip`` requirements take precedence (installed by
    ``_install_pip`` after provisioning); otherwise a ``pyproject.toml`` /
    ``setup.py`` root is ``pip install -e``'d; an ``entry`` script gets a
    shim in the env's ``bin/`` (plus ``requirements.txt`` when present); a
    ``binary`` is copied into the env's ``bin/``.
    """
    if spec.pip:
        # Declared pip requirements replace the editable install.
        notes.append("pip requirements declared; skipping editable install of the clone")
    elif (src / "pyproject.toml").exists() or (src / "setup.py").exists():
        ok = _run(
            ["conda", "run", "-n", plugin.conda_env, "pip", "install", "-e", str(src)],
            notes,
            ctx,
        )
        notes.append(
            "pip install -e <clone> completed" if ok else "pip install -e <clone> failed"
        )
    elif spec.entry:
        # Script-based repo: expose the entry script via a shim in env bin/.
        _make_shim(plugin, spec.entry, src, notes)
        if (src / "requirements.txt").exists():
            ok = _run(
                [
                    "conda", "run", "-n", plugin.conda_env,
                    "pip", "install", "-r", str(src / "requirements.txt"),
                ],
                notes,
                ctx,
            )
            notes.append(
                "pip install -r requirements.txt completed"
                if ok
                else "pip install -r requirements.txt failed"
            )
    elif spec.binary:
        # Precompiled binary shipped in the repo: copy it into env bin/.
        bin_path = _find_binary(src, spec.binary)
        if bin_path is None:
            notes.append(f"binary '{spec.binary}' not found in clone; marker only")
        else:
            env_path = conda_env_path(plugin.conda_env)
            if env_path is None:
                notes.append("could not resolve conda env path; binary not copied")
            else:
                target = env_path / "bin" / plugin.name
                shutil.copy2(bin_path, target)
                target.chmod(0o755)
                notes.append(f"copied {bin_path.name} -> {target}")


def _provision_git(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx
) -> None:
    src = _clone_source(plugin, spec, notes, ctx)
    if src is None:
        notes.append("git clone failed; env provisioning skipped")
        return

    env_file = None
    if spec.env_file:
        for cand in (plugin.plugin_dir / spec.env_file, src / spec.env_file):
            if cand.exists():
                env_file = cand
                break
    env_ok = False
    if conda_env_exists(plugin.conda_env):
        notes.append(f"conda env '{plugin.conda_env}' already present")
        env_ok = True
    elif env_file is not None:
        ok = _run(
            ["conda", "env", "create", "-n", plugin.conda_env, "-f", str(env_file)],
            notes,
            ctx,
        )
        notes.append(
            f"created conda env '{plugin.conda_env}' from {env_file}"
            if ok
            else f"conda env create failed from {env_file}"
        )
        env_ok = ok
    else:
        py = spec.python or "3.11"
        ok = _run(
            [
                "conda", "create", "-n", plugin.conda_env,
                "-c", "conda-forge", f"python={py}", "pip",
            ],
            notes,
            ctx,
        )
        notes.append(
            f"created minimal conda env '{plugin.conda_env}' (python {py}, no env_file)"
            if ok
            else f"minimal conda env create failed for '{plugin.conda_env}'"
        )
        env_ok = ok

    if env_ok:
        _install_packages(plugin, spec, notes, ctx)
    _install_source(plugin, spec, src, notes, ctx)


def _ensure_env(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx,
    env_name: str | None = None,
) -> bool:
    """Create the plugin's conda env from the declared stack.

    ``packages`` + ``channels`` first, then ``env_file`` (plugin dir), else a
    minimal python env (``spec.python`` or 3.11, with pip). Used by the
    ``conda`` and ``pip`` install types. Declared ``packages`` are also
    installed into a pre-existing env. ``env_name`` overrides the manifest
    env (the runner's per-machine ``plugins.<name>.conda_env`` override).
    Returns True when the env exists afterwards.
    """
    env = env_name or plugin.conda_env
    if conda_env_exists(env):
        notes.append(f"conda env '{env}' already present")
        _install_packages(plugin, spec, notes, ctx, env_name=env)
        return True
    if spec.packages:
        cmd = ["conda", "create", "-n", env]
        for ch in spec.channels:
            cmd += ["-c", ch]
        cmd += list(spec.packages)
        ok = _run(cmd, notes, ctx)
        notes.append(
            f"created conda env '{env}' with {', '.join(spec.packages)}"
            if ok
            else f"conda env create failed for '{env}'"
        )
        return ok
    if spec.env_file:
        env_file = plugin.plugin_dir / spec.env_file
        if env_file.exists():
            ok = _run(
                ["conda", "env", "create", "-n", env, "-f", str(env_file)],
                notes,
                ctx,
            )
            notes.append(
                f"created conda env '{env}' from {env_file}"
                if ok
                else f"conda env create failed from {env_file}"
            )
            if ok:
                _install_packages(plugin, spec, notes, ctx, env_name=env)
            return ok
        notes.append(f"env file '{spec.env_file}' not found; marker only")
        return False
    py = spec.python or "3.11"
    ok = _run(
        [
            "conda", "create", "-n", env,
            "-c", "conda-forge", f"python={py}", "pip",
        ],
        notes,
        ctx,
    )
    notes.append(
        f"created minimal conda env '{env}' (python {py})"
        if ok
        else f"minimal conda env create failed for '{env}'"
    )
    if ok:
        _install_packages(plugin, spec, notes, ctx, env_name=env)
    return ok


def ensure_plugin_env(
    plugin: BasePlugin,
    env_name: str | None = None,
    *,
    stream: bool = False,
    log_path: Path | None = None,
) -> tuple[bool, list[str]]:
    """Create the plugin's conda env from its install spec (run-time auto-create).

    Env-only scope: creates the env from ``packages``/``channels`` →
    ``env_file`` → a minimal python env, then installs the declared conda
    ``packages`` and ``pip`` requirements into it. It never clones sources,
    fetches archives, or writes the install marker — specs that need those
    (``git``/``download`` types, or ``conda`` with a git ``url``, e.g. the
    BOLTZ2 env+tool split) are rejected here so the caller can point the
    user at ``pifbif plugins install <name>`` instead.

    ``env_name`` overrides the manifest env (the runner's per-machine
    ``plugins.<name>.conda_env`` override). Returns ``(ok, notes)``; never
    raises. ``log_path`` receives the captured command output (the runner
    passes a ``cache/logs/<name>-autoenv-<ts>.log`` path).
    """
    spec = plugin.manifest().install or InstallSpec()
    if spec.type in ("git", "download"):
        return False, [
            f"install type '{spec.type}' needs source provisioning; "
            f"run `pifbif plugins install {plugin.name}`"
        ]
    if spec.type == "conda" and spec.url:
        return False, [
            "conda spec with a git url needs the tool clone; "
            f"run `pifbif plugins install {plugin.name}`"
        ]
    notes: list[str] = []
    ctx = _RunCtx(stream=stream, log=log_path)
    env = env_name or plugin.conda_env
    ok = _ensure_env(plugin, spec, notes, ctx, env_name=env)
    if ok:
        _install_pip(plugin, spec, notes, ctx, env_name=env)
        if spec.type == "manual":
            notes.append(
                "manual plugin: env created; remaining steps are up to the user "
                "(see plugin.yaml install notes)"
            )
    return ok, notes


def _provision_conda(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx
) -> None:
    """conda type: create the env from ``packages`` / ``env_file`` (or a
    minimal python env), then — when a git ``url`` is also declared — clone
    the repo and install it into the env (the env carries the runtime stack
    and the repo carries the tool itself, e.g. BOLTZ2). Declared ``pip``
    requirements are installed by ``_install_pip`` after provisioning."""
    if not (spec.packages or spec.env_file or spec.url or spec.pip):
        notes.append("no packages, env_file, url or pip declared; marker only")
        return
    if not _ensure_env(plugin, spec, notes, ctx):
        return
    if spec.url:
        src = _clone_source(plugin, spec, notes, ctx)
        if src is None:
            notes.append("git clone failed; source not installed into env")
            return
        _install_source(plugin, spec, src, notes, ctx)


def _provision_pip(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx
) -> None:
    """pip type: create the env from the declared stack (``packages`` /
    ``env_file`` / minimal python env) and install the declared ``pip``
    requirements into it — no source download (e.g. ``haddock3`` from PyPI).
    The requirements themselves are installed by ``_install_pip`` at the end
    of ``_provision``."""
    _ensure_env(plugin, spec, notes, ctx)


def _extract_archive(archive: Path, notes: list[str], ctx: _RunCtx) -> Path:
    name = archive.name
    stripped = False
    for suf in _DOWNLOAD_SUFFIXES:
        if name.endswith(suf):
            name = name[: -len(suf)]
            stripped = True
            break
    if not stripped:
        # Not an archive (e.g. a raw binary): nothing to extract; the file
        # itself is the artifact, so its parent dir is the search root.
        return archive.parent
    out = archive.parent / name
    if out.exists() and not out.is_dir():
        out = archive.parent / f"{name}_extracted"
    out.mkdir(parents=True, exist_ok=True)
    if archive.name.endswith(".deb"):
        ok = _run(["dpkg-deb", "-x", str(archive), str(out)], notes, ctx)
        if not ok:
            notes.append("dpkg-deb extraction failed")
        # App-bundle .debs place the app under usr/lib/<app> (e.g. ChimeraX);
        # return that root so ``entry`` / ``binary`` are relative to it.
        usr_lib = out / "usr" / "lib"
        if usr_lib.is_dir():
            apps = [d for d in usr_lib.iterdir() if d.is_dir() and (d / "bin").is_dir()]
            if len(apps) == 1:
                return apps[0]
        return out
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as zf:
            for member in zf.namelist():
                if member == "__MACOSX" or member.startswith("__MACOSX/"):
                    continue  # macOS archive junk
                zf.extract(member, out)
    elif tarfile.is_tarfile(archive):
        with tarfile.open(archive) as tf:
            tf.extractall(out, filter="data")
    return out


def _find_binary(root: Path, name: str) -> Path | None:
    for cand in (root / "bin" / name, root / name):
        if cand.is_file():
            return cand
    for p in sorted(root.rglob(name)):
        if p.is_file():
            return p
    return None


def _resolve_archive(
    plugin: BasePlugin, spec: InstallSpec, config: Config, notes: list[str]
) -> Path | None:
    """Locate the download artifact: a local ``file://`` / plain path is used
    as-is, otherwise the url is fetched into ``cache/downloads/<name>``."""
    url = spec.url
    if not url:
        notes.append("no download url declared; marker only")
        return None
    dest = config.cache_dir / "downloads" / plugin.name
    dest.mkdir(parents=True, exist_ok=True)
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme in ("", "file"):
        local = Path(parsed.path).expanduser()
        if local.exists():
            notes.append(f"using local archive: {local}")
            return local
        notes.append(f"local archive not found: {local}; marker only")
        return None
    fname = dest / (parsed.path.rsplit("/", 1)[-1] or "download")
    if not fname.exists():
        try:
            urllib.request.urlretrieve(url, fname)
            notes.append(f"downloaded {url} -> {fname}")
        except Exception as exc:  # noqa: BLE001 - provisioning must never be fatal
            notes.append(f"download failed ({exc}); marker only")
            return None
    else:
        notes.append(f"archive already present: {fname}")
    return fname


def _provision_binary(
    plugin: BasePlugin, spec: InstallSpec, extracted: Path, notes: list[str],
    ctx: _RunCtx,
) -> None:
    """Raw-binary flow: copy ``binary`` from the extracted tree into env bin/."""
    binary = spec.binary or plugin.name
    bin_path = _find_binary(extracted, binary)
    if bin_path is None:
        notes.append(f"binary '{binary}' not found in extracted archive; marker only")
        return
    if not _create_env(plugin, notes, ctx):
        notes.append("env creation failed; binary not copied")
        return
    env_path = conda_env_path(plugin.conda_env)
    if env_path is None:
        notes.append("could not resolve conda env path; binary not copied")
        return
    target = env_path / "bin" / binary
    shutil.copy2(bin_path, target)
    target.chmod(0o755)
    notes.append(f"copied {binary} -> {target}")


def _single_root(extracted: Path) -> Path:
    """The archive's top-level dir (archives usually wrap content in one dir)."""
    dirs = [d for d in extracted.iterdir() if d.is_dir() and d.name != "__MACOSX"]
    if len(dirs) == 1:
        return dirs[0]
    return extracted


def _find_package_root(root: Path) -> Path | None:
    """Shallowest dir under ``root`` holding a ``setup.py`` / ``pyproject.toml``."""
    cands = []
    for name in ("setup.py", "pyproject.toml"):
        cands.extend(p for p in root.rglob(name) if "__MACOSX" not in p.parts)
    if not cands:
        return None
    return min((p.parent for p in cands), key=lambda d: len(d.parts))


def _find_requirements(root: Path) -> Path | None:
    for p in sorted(root.rglob("requirements.txt")):
        if "__MACOSX" not in p.parts:
            return p
    return None


def _move_to_source(root: Path, src: Path, notes: list[str]) -> None:
    if src.exists() and any(src.iterdir()):
        notes.append(f"source already present: {src}")
        return
    if src.exists():
        shutil.rmtree(src, ignore_errors=True)
    src.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(root), str(src))
    notes.append(f"moved {root.name} -> {src}")


def _create_source_env(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx
) -> bool:
    """Env for a source distribution: from ``env_file`` when declared, else a
    minimal python env (``spec.python`` or 3.11). Declared ``packages`` are
    installed into the env afterwards (see ``_install_packages``)."""
    if conda_env_exists(plugin.conda_env):
        notes.append(f"conda env '{plugin.conda_env}' already present")
        _install_packages(plugin, spec, notes, ctx)
        return True
    env_file = None
    if spec.env_file:
        cand = plugin.plugin_dir / spec.env_file
        if cand.exists():
            env_file = cand
    if env_file is not None:
        ok = _run(
            ["conda", "env", "create", "-n", plugin.conda_env, "-f", str(env_file)],
            notes,
            ctx,
        )
        notes.append(
            f"created conda env '{plugin.conda_env}' from {env_file}"
            if ok
            else f"conda env create failed from {env_file}"
        )
        if ok:
            _install_packages(plugin, spec, notes, ctx)
        return ok
    py = spec.python or "3.11"
    ok = _run(
        [
            "conda", "create", "-n", plugin.conda_env,
            "-c", "conda-forge", f"python={py}", "pip",
        ],
        notes,
        ctx,
    )
    notes.append(
        f"created minimal conda env '{plugin.conda_env}' (python {py})"
        if ok
        else f"minimal conda env create failed for '{plugin.conda_env}'"
    )
    if ok:
        _install_packages(plugin, spec, notes, ctx)
    return ok


def _run_setup(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx
) -> None:
    """Run the declared ``setup`` shell command in ``plugin_dir/source``.

    Executed after provisioning, under the plugin's conda env when it exists
    (so env packages such as ``unzip`` are available), otherwise with the
    system ``sh``. Best-effort; the outcome is recorded in ``notes``.
    """
    if not spec.setup:
        return
    src = plugin.plugin_dir / "source"
    if not src.is_dir():
        notes.append(f"setup skipped: no source dir at {src}")
        return
    if plugin.conda_env is not None and conda_env_exists(plugin.conda_env):
        cmd = ["conda", "run", "-n", plugin.conda_env, "sh", "-c", spec.setup]
    else:
        cmd = ["sh", "-c", spec.setup]
    ok = _run(cmd, notes, ctx, cwd=src)
    notes.append(f"setup completed in {src}" if ok else f"setup failed in {src}")


def _make_shim(plugin: BasePlugin, entry: str, src: Path, notes: list[str]) -> None:
    """Drop a ``<name>`` shim in the env's bin/ that runs ``<entry>`` with
    the source root as the working directory. ``.py`` entries run under the
    env's python; anything else is exec'd directly (self-contained launcher)."""
    env_path = conda_env_path(plugin.conda_env)
    if env_path is None:
        notes.append("could not resolve conda env path; shim not created")
        return
    shim = env_path / "bin" / plugin.name
    cmd = f'exec python {entry} "$@"' if entry.endswith(".py") else f'exec {entry} "$@"'
    shim.write_text(f"#!/bin/sh\ncd {src} || exit 1\n{cmd}\n")
    shim.chmod(0o755)
    notes.append(f"created shim {shim} ({entry}, cwd {src})")


def _provision_download(
    plugin: BasePlugin, spec: InstallSpec, config: Config, notes: list[str],
    ctx: _RunCtx,
) -> None:
    archive = _resolve_archive(plugin, spec, config, notes)
    if archive is None:
        return
    extracted = _extract_archive(archive, notes, ctx)

    if spec.binary:
        _provision_binary(plugin, spec, extracted, notes, ctx)
        return

    # Source-distribution flows: the archive carries a runnable script or a
    # python package; move it into plugin_dir/source and build the env.
    src = plugin.plugin_dir / "source"
    if spec.entry:
        _move_to_source(_single_root(extracted), src, notes)
        if _create_source_env(plugin, spec, notes, ctx):
            _make_shim(plugin, spec.entry, src, notes)
            if spec.env_file is None and (src / "requirements.txt").exists():
                ok = _run(
                    [
                        "conda", "run", "-n", plugin.conda_env,
                        "pip", "install", "-r", str(src / "requirements.txt"),
                    ],
                    notes,
                    ctx,
                )
                notes.append(
                    "pip install -r requirements.txt completed"
                    if ok
                    else "pip install -r requirements.txt failed"
                )
        return

    pkg = _find_package_root(extracted)
    if pkg is not None:
        _move_to_source(pkg, src, notes)
        if _create_source_env(plugin, spec, notes, ctx):
            ok = _run(
                ["conda", "run", "-n", plugin.conda_env, "pip", "install", "-e", str(src)],
                notes,
                ctx,
            )
            notes.append(
                "pip install -e <source> completed"
                if ok
                else "pip install -e <source> failed"
            )
        return

    req = _find_requirements(extracted)
    if req is not None:
        _move_to_source(req.parent, src, notes)
        if _create_source_env(plugin, spec, notes, ctx):
            ok = _run(
                [
                    "conda", "run", "-n", plugin.conda_env,
                    "pip", "install", "-r", str(src / "requirements.txt"),
                ],
                notes,
                ctx,
            )
            notes.append(
                "pip install -r requirements.txt completed"
                if ok
                else "pip install -r requirements.txt failed"
            )
        return

    notes.append("no binary, python package or requirements.txt found; marker only")


def _provision_manual(
    plugin: BasePlugin, spec: InstallSpec, notes: list[str], ctx: _RunCtx
) -> None:
    """Manual flow: the user provisions the artifact themselves (e.g. into
    ``plugin_dir/source``). We still create the env so ``conda run -n <env>``
    works, and expose a declared ``entry`` shim or ``binary`` from
    ``plugin_dir/source`` when present."""
    src = plugin.plugin_dir / "source"
    if _create_source_env(plugin, spec, notes, ctx):
        if spec.entry:
            _make_shim(plugin, spec.entry, src, notes)
        elif spec.binary:
            bin_path = _find_binary(src, spec.binary) if src.exists() else None
            if bin_path is None:
                notes.append(
                    f"binary '{spec.binary}' not found in {src}; "
                    "place it there and re-run install"
                )
            else:
                env_path = conda_env_path(plugin.conda_env)
                if env_path is None:
                    notes.append("could not resolve conda env path; binary not copied")
                else:
                    target = env_path / "bin" / spec.binary
                    shutil.copy2(bin_path, target)
                    target.chmod(0o755)
                    notes.append(f"copied {bin_path.name} -> {target}")
    if spec.url:
        notes.append(f"reference: {spec.url}")
    notes.append("manual install: remaining steps are up to the user")


def _provision(plugin: BasePlugin, config: Config, ctx: _RunCtx) -> list[str]:
    """Best-effort provisioning; returns outcome notes (never raises)."""
    notes: list[str] = []
    spec = plugin.manifest().install or InstallSpec()
    if plugin.plugin_dir is None:
        notes.append("no plugin dir; marker only")
        return notes
    try:
        if spec.type == "git":
            _provision_git(plugin, spec, notes, ctx)
        elif spec.type == "conda":
            _provision_conda(plugin, spec, notes, ctx)
        elif spec.type == "pip":
            _provision_pip(plugin, spec, notes, ctx)
        elif spec.type == "download":
            _provision_download(plugin, spec, config, notes, ctx)
        else:
            _provision_manual(plugin, spec, notes, ctx)
        _install_pip(plugin, spec, notes, ctx)
        _run_setup(plugin, spec, notes, ctx)
    except Exception as exc:  # noqa: BLE001 - provisioning must never be fatal
        notes.append(f"unexpected provisioning error: {exc}")
    return notes


def install_plugin(
    plugin: BasePlugin, config: Config, stream: bool = False
) -> tuple[bool, list[str]]:
    """Mark an external plugin installed (and provision best-effort).

    ``stream`` runs provisioning commands with inherited stdio so native
    progress output (pip download bars, conda spinners, git clone
    percentages) renders live. Otherwise output is captured and appended to
    ``cache/logs/<name>-<timestamp>.log`` (the path is recorded in the
    marker as ``log``).
    """
    if not plugin.is_external:
        return True, ["in-process plugin; nothing to install"]
    if plugin.plugin_dir is None:
        return False, ["plugin has no directory to install into"]
    spec = plugin.manifest().install or InstallSpec()
    log = None
    if not stream:
        stamp = datetime.now(UTC).strftime("%Y%m%dT%H%M%SZ")
        log = config.cache_dir / "logs" / f"{plugin.name}-{stamp}.log"
    ctx = _RunCtx(stream=stream, log=log)
    notes = _provision(plugin, config, ctx)
    marker = {
        "name": plugin.name,
        "version": plugin.version,
        "conda_env": plugin.conda_env,
        "install_type": spec.type,
        "url": spec.url,
        "installed_at": datetime.now(UTC).isoformat(),
        "notes": notes,
    }
    if log is not None:
        marker["log"] = str(log)
    write_marker(plugin, marker)
    return True, notes


def uninstall_plugin(
    plugin: BasePlugin, purge: bool = False, config: Config | None = None
) -> tuple[bool, str]:
    """Uninstall a plugin: remove everything that makes ``is_installed`` true.

    A plugin is installed when its marker exists **or** its conda env exists
    (see ``is_installed``). Plain uninstall removes the marker (if present)
    and the conda env (if present), leaving the clone (``plugin_dir/source``)
    and downloads in place for a quick reinstall. ``purge`` additionally
    removes the clone and ``cache/downloads/<name>`` — and will clean those
    up even when the plugin is no longer "installed" (leftover artifacts).
    ``plugin.yaml`` and the rest of the plugin dir are never touched.
    Returns ``(False, "not installed")`` only when there is nothing to remove.
    """
    mp = marker_path(plugin)
    had_marker = mp is not None and mp.exists()
    env_exists = plugin.conda_env is not None and conda_env_exists(plugin.conda_env)
    src = plugin.plugin_dir / "source" if plugin.plugin_dir is not None else None
    had_src = src is not None and src.exists()
    dl = config.cache_dir / "downloads" / plugin.name if config is not None else None
    had_dl = dl is not None and dl.exists()

    if purge:
        if not (had_marker or env_exists or had_src or had_dl):
            return False, "not installed"
    elif not (had_marker or env_exists):
        return False, "not installed"

    parts: list[str] = []
    if had_marker:
        mp.unlink()
        parts.append("marker removed")
    if env_exists:
        ok = _run(["conda", "env", "remove", "-n", plugin.conda_env, "-y"], [])
        parts.append("conda env removed" if ok else "conda env remove failed")
    if not purge:
        return True, "uninstalled: " + "; ".join(parts) + " (clone/downloads left in place)"
    if had_src:
        shutil.rmtree(src, ignore_errors=True)
        parts.append("clone removed")
    if had_dl:
        shutil.rmtree(dl, ignore_errors=True)
        parts.append("downloads removed")
    return True, "uninstalled: " + "; ".join(parts)
