"""Newer releases: ``spimprep update`` and a once-a-day notice.

The latest version comes from PyPI. How to update depends on how spimprep was
installed:

- ``uv tool install`` (recommended): the tool environment holds a
  ``uv-receipt.toml``. An unpinned install is upgraded with
  ``uv tool upgrade``; a pinned one (``spimprep-core==X`` with a lock file) is
  reinstalled at the new version with that version's lock file.
- pip in a virtual environment: ``pip install -U``.
- a container or a source checkout: instructions only.

The notice never delays a command: it prints what an earlier check found, and
refreshes that check (at most once a day) in a background thread. Set
``SPIMPREP_NO_UPDATE_CHECK=1`` to turn it off.
"""

from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import urllib.request
from dataclasses import dataclass
from importlib import metadata
from pathlib import Path

from . import __version__

log = logging.getLogger("spimprep")

DIST = "spimprep-core"
PYPI_URL = f"https://pypi.org/pypi/{DIST}/json"
LOCK_URL = (
    "https://raw.githubusercontent.com/khanlab/SPIMprep/spimprep-core-v{version}"
    "/spimprep_core/deploy/{file}"
)
TORCH_INDEX = "https://download.pytorch.org/whl/{variant}"
# Windows GPU: PyPI's Windows torch is CPU-only and there is no Windows GPU lock
# file, so a pinned update keeps this CUDA 12.4 torch build (README, "GPU on Windows").
WINDOWS_GPU_TORCH = "torch==2.6.0+cu124"
CHECK_EVERY_S = 24 * 3600
NO_CHECK_ENV = "SPIMPREP_NO_UPDATE_CHECK"


# ---- versions ---------------------------------------------------------------


def parse_version(v: str) -> tuple:
    """Sortable key: release numbers, then final releases after pre/dev ones."""
    m = re.match(r"v?(\d+(?:\.\d+)*)(.*)", v.strip())
    if not m:
        return ((0,), 0)
    release = tuple(int(x) for x in m.group(1).split("."))
    while len(release) > 1 and release[-1] == 0:
        release = release[:-1]
    rest = m.group(2).split("+")[0]
    if not rest:
        final = 1
    elif re.match(r"\.?post", rest):
        final = 2
    else:  # a, b, rc, dev
        final = 0
    return (release, final)


def is_newer(candidate: str, current: str) -> bool:
    return parse_version(candidate) > parse_version(current)


def latest_version(timeout: float = 5.0) -> str | None:
    """Newest release on PyPI, or None when PyPI can't be reached."""
    try:
        with urllib.request.urlopen(PYPI_URL, timeout=timeout) as r:
            return json.load(r)["info"]["version"]
    except Exception as e:  # noqa: BLE001 - offline, proxy, PyPI down
        log.debug("update check failed: %s", e)
        return None


# ---- how spimprep is installed ------------------------------------------------


@dataclass
class Install:
    kind: str  # "uv-tool", "pip", "source", "container"
    pinned: bool = False
    gpu: bool = False
    python: str = "3.12"
    prefix: str = sys.prefix


def _gpu_installed() -> bool:
    try:
        metadata.version("cupy-cuda12x")
        return True
    except metadata.PackageNotFoundError:
        return False


def detect_install(prefix: str | Path | None = None) -> Install:
    prefix = Path(prefix or sys.prefix)
    gpu = _gpu_installed()
    if os.environ.get("APPTAINER_CONTAINER") or os.environ.get("SINGULARITY_CONTAINER"):
        return Install("container", gpu=gpu, prefix=str(prefix))
    if Path("/.dockerenv").exists() and str(prefix).startswith("/opt/"):
        return Install("container", gpu=gpu, prefix=str(prefix))
    receipt = prefix / "uv-receipt.toml"
    if receipt.exists():
        text = receipt.read_text(encoding="utf-8")
        pinned = bool(re.search(rf'name = "{DIST}"[^}}]*specifier = "==', text))
        gpu = gpu or "whl/cu" in text or '"gpu"' in text
        py = re.search(r'^python = "([^"]+)"', text, re.M)
        return Install(
            "uv-tool",
            pinned=pinned,
            gpu=gpu,
            python=py.group(1) if py else "3.12",
            prefix=str(prefix),
        )
    try:
        dist = metadata.distribution(DIST)
    except metadata.PackageNotFoundError:  # e.g. the source folder on PYTHONPATH
        return Install("source", gpu=gpu, prefix=str(prefix))
    try:
        direct = json.loads(dist.read_text("direct_url.json") or "{}")
        editable = bool(direct.get("dir_info", {}).get("editable"))
    except ValueError:
        editable = False
    return Install("source" if editable else "pip", gpu=gpu, prefix=str(prefix))


def update_command(
    inst: Install, version: str, platform: str = sys.platform
) -> list[str] | None:
    """The command that updates this installation to `version` (None: no command)."""
    spec = f"{DIST}[gpu]" if inst.gpu else DIST
    if inst.kind == "uv-tool":
        if not inst.pinned:
            return ["uv", "tool", "upgrade", DIST]
        if inst.gpu and platform.startswith("win"):
            variant, extra = "cu124", ["--with", WINDOWS_GPU_TORCH]
        elif inst.gpu:
            variant = "cu124"
            extra = [
                "--with-requirements",
                LOCK_URL.format(version=version, file="requirements-gpu-linux.txt"),
            ]
        else:
            variant = "cpu"
            extra = [
                "--with-requirements",
                LOCK_URL.format(version=version, file="requirements-cpu.txt"),
            ]
        return [
            "uv",
            "tool",
            "install",
            "--python",
            inst.python,
            "--force",
            "--index",
            TORCH_INDEX.format(variant=variant),
            "--index-strategy",
            "unsafe-best-match",
            *extra,
            f"{spec}=={version}",
        ]
    if inst.kind == "pip":
        return [sys.executable, "-m", "pip", "install", "--upgrade", spec]
    return None


def instructions(inst: Install, version: str) -> str:
    if inst.kind == "container":
        return (
            "spimprep runs in a container; use the image of the new release:\n"
            f"  docker pull ghcr.io/khanlab/spimprep-core:{version}\n"
            f"  apptainer build spimprep-core-{version}.sif "
            f"docker://ghcr.io/khanlab/spimprep-core:{version}"
        )
    if inst.kind == "source":
        return (
            "spimprep runs from a source checkout; update it with git "
            f"(e.g. git checkout spimprep-core-v{version})."
        )
    return ""


# ---- spimprep update ------------------------------------------------------------


def command_line(cmd: list[str]) -> str:
    """How a command is shown to the user (cmd.exe quoting on Windows)."""
    return subprocess.list2cmdline(cmd) if os.name == "nt" else _shell_join(cmd)


def status(timeout: float = 5.0) -> dict:
    """What ``spimprep update --dry-run`` would do, as data (for ``spimprep serve``).

    ``latest`` is None when PyPI can't be reached; ``command`` is None when there
    is nothing to run (up to date, or a container/source install: see
    ``instructions``).
    """
    latest = latest_version(timeout)
    if latest is not None:
        _write_cache(latest)
    inst = detect_install()
    newer = latest is not None and is_newer(latest, __version__)
    cmd = update_command(inst, latest) if newer else None
    return {
        "installed": __version__,
        "latest": latest,
        "update_available": newer,
        "install": inst.kind,
        "pinned": inst.pinned,
        "gpu": inst.gpu,
        "command": cmd,
        "command_line": command_line(cmd) if cmd else None,
        "instructions": (instructions(inst, latest) or None) if newer else None,
        "replace_after_exit": os.name == "nt" and inst.kind == "uv-tool",
    }


def resolve(cmd: list[str]) -> list[str]:
    """`uv` as a full path; LookupError when it isn't on PATH."""
    if cmd[0] != "uv":
        return cmd
    uv = shutil.which("uv")
    if uv is None:
        raise LookupError("uv is not on PATH; run the update command where uv works")
    return [uv, *cmd[1:]]


def run_after_exit(cmd: list[str], delay_s: int = 3) -> None:
    """Windows: run `cmd` in a new console window once this process has exited
    (the files of a running spimprep can't be replaced)."""
    script = (
        f"timeout /t {int(delay_s)} /nobreak >nul & "
        f"{subprocess.list2cmdline(cmd)} & pause"
    )
    subprocess.Popen(
        ["cmd", "/c", script],
        creationflags=getattr(subprocess, "CREATE_NEW_CONSOLE", 0),
        close_fds=True,
    )


def run_update(check_only: bool = False, dry_run: bool = False) -> int:
    latest = latest_version()
    if latest is None:
        sys.stderr.write("Could not reach PyPI to look up the latest version.\n")
        return 1
    _write_cache(latest)
    if not is_newer(latest, __version__):
        sys.stdout.write(f"spimprep {__version__} is up to date (latest {latest}).\n")
        return 0
    sys.stdout.write(f"spimprep {latest} is available (installed: {__version__}).\n")
    if check_only:
        return 0
    inst = detect_install()
    cmd = update_command(inst, latest)
    if cmd is None:
        sys.stdout.write(instructions(inst, latest) + "\n")
        return 0
    sys.stdout.write(f"Running: {command_line(cmd)}\n")
    if dry_run:
        return 0
    try:
        cmd = resolve(cmd)
    except LookupError as e:
        sys.stderr.write(f"{e}.\n")
        return 1
    if os.name == "nt" and inst.kind == "uv-tool":
        run_after_exit(cmd)
        sys.stdout.write("The update continues in a new window.\n")
        return 0
    return subprocess.call(cmd)


def _shell_join(cmd: list[str]) -> str:
    import shlex

    return " ".join(shlex.quote(c) for c in cmd)


# ---- daily notice ----------------------------------------------------------------


def cache_path() -> Path:
    if os.name == "nt":
        base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local")
    else:
        base = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache")
    return base / "spimprep" / "update-check.json"


def _read_cache() -> dict:
    try:
        return json.loads(cache_path().read_text(encoding="utf-8"))
    except Exception:  # noqa: BLE001
        return {}


def _write_cache(latest: str | None) -> None:
    try:
        p = cache_path()
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_suffix(f".{os.getpid()}.tmp")
        tmp.write_text(json.dumps({"checked": time.time(), "latest": latest}))
        os.replace(tmp, p)
    except Exception as e:  # noqa: BLE001 - read-only home etc.
        log.debug("could not write %s: %s", cache_path(), e)


def notice() -> threading.Thread | None:
    """Logs a newer release found by an earlier check; refreshes the check if stale."""
    if os.environ.get(NO_CHECK_ENV, "").strip() not in ("", "0"):
        return None
    cached = _read_cache()
    latest = cached.get("latest")
    if latest and is_newer(latest, __version__):
        log.info(
            "spimprep %s is available (installed: %s); update with: spimprep update",
            latest,
            __version__,
        )
    if time.time() - cached.get("checked", 0) < CHECK_EVERY_S:
        return None
    t = threading.Thread(
        target=lambda: _write_cache(latest_version(timeout=3) or latest),
        name="spimprep-update-check",
        daemon=True,
    )
    t.start()
    return t
