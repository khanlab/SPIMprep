"""Provenance: version, environment, inputs and step timings of a run.

The record lives in ``WORK/qc/provenance.json`` and is updated by every step
(steps may run on different machines, so each step records its own host and
version). A copy goes into the outputs: the OME-Zarr root attributes
(``spimprep``) and the ``.ims`` file (``DataSetInfo/SPIMprep`` attributes and
the ``SPIMprep/provenance`` dataset with the JSON).

Nothing here initialises CUDA: GPUs are listed with ``nvidia-smi``, because a
CUDA context in the parent process breaks forked GPU workers.
"""

from __future__ import annotations

import contextlib
import datetime
import json
import logging
import os
import platform
import shutil
import socket
import subprocess
import sys
import time
from functools import lru_cache
from importlib import metadata
from pathlib import Path

from . import __version__

log = logging.getLogger("spimprep")

PROVENANCE_JSON = "qc/provenance.json"
DIST_NAME = "spimprep-core"
# packages whose versions change results or speed
PACKAGES = (
    "spimprep-core",
    "numpy",
    "scipy",
    "dask",
    "zarr",
    "h5py",
    "tifffile",
    "scikit-image",
    "torch",
    "basicpy",
    "multiview-stitcher",
    "cupy-cuda12x",
    "cupy-cuda11x",
    "cupy",
)


def now() -> str:
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


@lru_cache(maxsize=None)
def git_commit() -> str | None:
    """Commit the package was installed from: $SPIMPREP_GIT_COMMIT (set in the
    container images), PEP 610 direct_url.json for ``pip/uv install git+...``,
    else ``git`` in a source checkout (editable install). None for a wheel from
    an index."""
    env = os.environ.get("SPIMPREP_GIT_COMMIT", "").strip()
    if env and env != "unknown":
        return env
    try:
        text = metadata.distribution(DIST_NAME).read_text("direct_url.json")
        if text:
            vcs = json.loads(text).get("vcs_info") or {}
            if vcs.get("commit_id"):
                return vcs["commit_id"]
    except metadata.PackageNotFoundError:
        pass
    except (ValueError, OSError):
        pass
    src = Path(__file__).resolve().parent
    if shutil.which("git") is None:
        return None
    try:
        out = subprocess.run(
            ["git", "-C", str(src), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=10,
        )
        if out.returncode != 0:
            return None
        commit = out.stdout.strip()
        dirty = subprocess.run(
            ["git", "-C", str(src), "status", "--porcelain", "--untracked-files=no"],
            capture_output=True,
            text=True,
            timeout=10,
        )
        if dirty.returncode == 0 and dirty.stdout.strip():
            commit += "-dirty"
        return commit
    except (OSError, subprocess.SubprocessError):
        return None


def version_string() -> str:
    """'0.1.0', or '0.1.0+g1234abcd' when the commit is known and the version
    does not already name one (dev builds: '0.1.1.dev3+g1234abc')."""
    commit = git_commit()
    if commit and "+" not in __version__:
        return f"{__version__}+g{commit[:8]}"
    return __version__


def package_versions() -> dict:
    out = {}
    for name in PACKAGES:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            pass
    return out


def _memory_bytes() -> int | None:
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (AttributeError, ValueError, OSError):
        pass
    if sys.platform == "win32":
        try:
            import ctypes

            class _MemStatus(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            st = _MemStatus()
            st.dwLength = ctypes.sizeof(st)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(st))
            return int(st.ullTotalPhys)
        except Exception:  # noqa: BLE001
            return None
    return None


@lru_cache(maxsize=None)
def gpus() -> list:
    """NVIDIA GPUs from nvidia-smi (no CUDA initialisation)."""
    exe = shutil.which("nvidia-smi")
    if exe is None:
        return []
    try:
        out = subprocess.run(
            [
                exe,
                "--query-gpu=name,memory.total,driver_version",
                "--format=csv,noheader,nounits",
            ],
            capture_output=True,
            text=True,
            timeout=20,
        )
    except (OSError, subprocess.SubprocessError):
        return []
    if out.returncode != 0:
        return []
    res = []
    for line in out.stdout.strip().splitlines():
        parts = [p.strip() for p in line.split(",")]
        if len(parts) == 3:
            name, mem, driver = parts
            res.append({"name": name, "memory_mib": _int(mem), "driver": driver})
    return res


def _int(s):
    try:
        return int(float(s))
    except ValueError:
        return s


def host_info() -> dict:
    from .config import available_cpus

    info = {
        "hostname": socket.gethostname(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "cpus": os.cpu_count(),
        "cpus_available": available_cpus(),
        "memory_bytes": _memory_bytes(),
        "gpus": gpus(),
    }
    for var in ("SLURM_JOB_ID", "SLURM_CPUS_PER_TASK", "SLURM_MEM_PER_NODE"):
        if os.environ.get(var):
            info[var.lower()] = os.environ[var]
    for var in ("APPTAINER_CONTAINER", "SINGULARITY_CONTAINER"):
        if os.environ.get(var):
            info["container"] = os.environ[var]
            break
    if Path("/.dockerenv").exists():
        info.setdefault("container", "docker")
    return info


def software() -> dict:
    return {
        "spimprep_core": __version__,
        "git_commit": git_commit(),
        "packages": package_versions(),
    }


def input_listing(source_dir, files) -> dict:
    """File names (relative to source_dir) and sizes of the input."""
    source_dir = Path(source_dir)
    entries = []
    total = 0
    for name in files:
        try:
            size = (source_dir / name).stat().st_size
        except OSError:
            size = None
        entries.append({"name": str(name), "size": size})
        total += size or 0
    return {
        "source_dir": str(source_dir),
        "n_files": len(entries),
        "total_bytes": total,
        "files": entries,
    }


# ----------------------------------------------------------------------
def load(work) -> dict:
    path = Path(work) / PROVENANCE_JSON
    if path.exists():
        try:
            return json.loads(path.read_text())
        except ValueError:
            log.warning("unreadable %s; starting a new one", path)
    return {}


def save(work, doc: dict) -> None:
    path = Path(work) / PROVENANCE_JSON
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(doc, indent=1, default=str))
    os.replace(tmp, path)


def update(work, **fields) -> dict:
    doc = load(work)
    doc.update(fields)
    save(work, doc)
    return doc


def record_step(
    work, step: str, cfg: dict | None, started: str, seconds: float, **extra
) -> dict:
    """Append a step record (and the config it ran with) to the provenance."""
    doc = load(work)
    doc["spimprep_core"] = __version__
    doc["git_commit"] = git_commit()
    if cfg is not None:
        doc["config"] = cfg
    rec = {
        "step": step,
        "started": started,
        "finished": now(),
        "seconds": round(seconds, 1),
        "command": list(sys.argv),
        "software": software(),
        "host": host_info(),
    }
    rec.update(extra)
    doc.setdefault("steps", []).append(rec)
    save(work, doc)
    return doc


@contextlib.contextmanager
def step(work, name: str, cfg: dict | None, **extra):
    """Time a step and record it on success."""
    started, t0 = now(), time.time()
    yield
    record_step(work, name, cfg, started, time.time() - t0, **extra)


def output_record(doc: dict) -> dict:
    """The provenance stored with an output (the work record plus when the
    output was written and by which version)."""
    out = dict(doc)
    out["spimprep_core"] = __version__
    out["git_commit"] = git_commit()
    out["written"] = now()
    return out


def summary(doc: dict) -> dict:
    """Short string fields for places that hold only a few attributes (.ims)."""
    inputs = doc.get("inputs") or {}
    steps = doc.get("steps") or []
    hosts = sorted({(s.get("host") or {}).get("hostname", "") for s in steps} - {""})
    return {
        "Version": str(doc.get("spimprep_core", __version__)),
        "GitCommit": str(doc.get("git_commit") or ""),
        "Written": str(doc.get("written") or now()),
        "Source": str(inputs.get("source_dir", "")),
        "SourceFiles": str(inputs.get("n_files", "")),
        "SourceBytes": str(inputs.get("total_bytes", "")),
        "Steps": ", ".join(
            s["step"] + (f" {s['seconds']:.0f}s" if "seconds" in s else "")
            for s in steps
        ),
        "Hosts": ", ".join(hosts),
    }
