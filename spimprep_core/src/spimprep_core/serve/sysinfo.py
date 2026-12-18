"""What the helper's computer offers (browserlink.sysinfo), and spimprep's
optional abilities."""

from __future__ import annotations

from browserlink.sysinfo import (  # noqa: F401
    gpus,
    has_module,
    memory_bytes,
    parse_nvidia_smi,
    platform_info,
)


def features(gpu_list: list) -> list[str]:
    """Optional abilities of this helper (the site hides what isn't listed)."""
    f = ["check", "files", "runs", "update", "queue", "work_root"]
    if has_module("h5py"):
        f.append("imaris")
    if gpu_list and has_module("cupy"):
        f.append("gpu")
    return f
