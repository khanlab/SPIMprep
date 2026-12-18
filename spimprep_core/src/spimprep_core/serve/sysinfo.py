"""What the helper's computer offers: CPUs, memory, GPUs (``nvidia-smi``)."""

from __future__ import annotations

import importlib.util
import os
import platform
import shutil
import subprocess


def memory_bytes() -> int | None:
    if os.name == "nt":
        try:
            import ctypes

            class MEMORYSTATUSEX(ctypes.Structure):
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

            st = MEMORYSTATUSEX()
            st.dwLength = ctypes.sizeof(st)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(st)):  # type: ignore[attr-defined]
                return int(st.ullTotalPhys)
        except Exception:  # noqa: BLE001
            return None
        return None
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return None


def gpus(timeout: float = 5.0) -> list[dict]:
    """NVIDIA GPUs from ``nvidia-smi`` (empty without it); no CUDA needed here."""
    exe = shutil.which("nvidia-smi")
    if exe is None:
        return []
    try:
        out = subprocess.run(
            [exe, "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=True,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return []
    return parse_nvidia_smi(out)


def parse_nvidia_smi(text: str) -> list[dict]:
    found = []
    for line in text.splitlines():
        name, _, mem = line.rpartition(",")
        name, mem = name.strip(), mem.strip()
        if not name:
            continue
        try:
            mem_bytes = int(float(mem) * 1024 * 1024)  # MiB
        except ValueError:
            mem_bytes = None
        found.append({"name": name, "memory_bytes": mem_bytes})
    return found


def platform_info() -> dict:
    return {
        "os": platform.system(),
        "release": platform.release(),
        "machine": platform.machine(),
        "python": platform.python_version(),
    }


def has_module(name: str) -> bool:
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError):
        return False


def features(gpu_list: list) -> list[str]:
    """Optional abilities of this helper (the site hides what isn't listed)."""
    f = ["check", "files", "runs", "update", "queue", "work_root"]
    if has_module("h5py"):
        f.append("imaris")
    if gpu_list and has_module("cupy"):
        f.append("gpu")
    return f
