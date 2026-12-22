"""Configuration: packaged defaults, merged with YAML files and overrides."""

from __future__ import annotations

import copy
import os
from importlib import resources
from pathlib import Path
from typing import Any

import yaml

WORK_CONFIG = "config.yaml"


def defaults() -> dict:
    text = resources.files("spimprep_core").joinpath("defaults.yaml").read_text()
    return yaml.safe_load(text)


def deep_merge(base: dict, update: dict | None) -> dict:
    """Recursive merge (update wins); returns a new dict."""
    out = copy.deepcopy(base)
    for k, v in (update or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def set_key(cfg: dict, dotted: str, value: Any) -> None:
    """Set cfg['a']['b'] = value for dotted key 'a.b'."""
    keys = dotted.split(".")
    d = cfg
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = value


def parse_set(expr: str) -> tuple[str, Any]:
    """'a.b=value' -> ('a.b', yaml-parsed value)."""
    if "=" not in expr:
        raise ValueError(f"--set expects KEY=VALUE, got {expr!r}")
    key, val = expr.split("=", 1)
    return key.strip(), yaml.safe_load(val)


def load(
    work: str | os.PathLike | None = None,
    config_files: list | None = None,
    overrides: dict | None = None,
    saved: dict | None = None,
) -> dict:
    """defaults < saved (settings of an earlier run) < WORK/config.yaml < config
    files < overrides (dotted keys)."""
    cfg = deep_merge(defaults(), saved)
    if work is not None and (Path(work) / WORK_CONFIG).exists():
        cfg = deep_merge(cfg, yaml.safe_load((Path(work) / WORK_CONFIG).read_text()))
    for f in config_files or []:
        cfg = deep_merge(cfg, yaml.safe_load(Path(f).read_text()) or {})
    for k, v in (overrides or {}).items():
        if v is not None:
            set_key(cfg, k, v)
    return cfg


def save(cfg: dict, work: str | os.PathLike) -> None:
    from . import provenance

    Path(work).mkdir(parents=True, exist_ok=True)
    header = (
        f"# written by spimprep-core {provenance.version_string()} "
        f"on {provenance.now()}\n"
    )
    (Path(work) / WORK_CONFIG).write_text(header + yaml.safe_dump(cfg, sort_keys=False))


def available_cpus() -> int:
    """CPUs this process may use (respects affinity, e.g. a slurm allocation)."""
    if hasattr(os, "process_cpu_count"):  # Python 3.13+
        return os.process_cpu_count() or 1
    if hasattr(os, "sched_getaffinity"):  # Linux
        return len(os.sched_getaffinity(0)) or 1
    return os.cpu_count() or 1


def n_workers(cfg: dict) -> int:
    w = cfg.get("workers", "auto")
    if w in (None, "auto", 0):
        return available_cpus()
    return int(w)
