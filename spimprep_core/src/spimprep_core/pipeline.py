"""Python API: each step reads and writes a work directory, so steps can be run
separately (``spimprep import`` ... ``spimprep fuse``) or together (``run``).

WORK/
  config.yaml            settings last used
  layout.json            tiles, channels, stage positions, spacing
  raw.zarr               imported tiles (tile, c, z, y, x)
  flatfield/channel-NN/  BaSiC models
  flatcorr.zarr          flatfield-corrected tiles (3D chunks)
  affines.npz            registration affines (tile_<i>, 4x4 world zyx)
  tilegains.npz          per-tile intensity gains
  qc/                    channelscores.json, registration.json, tilegains.json,
                         fusionstats.json
"""

from __future__ import annotations

import logging
import shutil
import time
from pathlib import Path

from . import config as config_mod
from . import parallel
from .steps import flatfield as flatfield_step
from .steps.fuse import fuse as fuse_step
from .steps.import_tiles import import_tiles
from .steps.register import register as register_step

log = logging.getLogger("spimprep")


def _prepare(cfg: dict, work) -> None:
    parallel.set_start_method(cfg.get("start_method", "auto"))
    config_mod.save(cfg, work)


def run_import(src_dir, work, cfg: dict):
    _prepare(cfg, work)
    return import_tiles(src_dir, work, cfg)


def run_flatfield(work, cfg: dict, fit: bool = True, apply: bool = True):
    _prepare(cfg, work)
    if not cfg["flatfield"].get("enabled", True):
        log.info("flatfield correction disabled")
        return None
    if fit:
        flatfield_step.fit(work, cfg)
    if apply:
        flatfield_step.apply(work, cfg)


def run_register(work, cfg: dict):
    _prepare(cfg, work)
    return register_step(work, cfg)


def run_fuse(work, out_path, cfg: dict):
    _prepare(cfg, work)
    return fuse_step(work, out_path, cfg)


def default_work_dir(out_path) -> Path:
    out = Path(out_path)
    name = out.name
    for suffix in (".ome.zarr", ".zarr"):
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return out.with_name(name + "_work")


def run_all(src_dir, out_path, cfg: dict, work=None, clean_work: bool = False):
    work = Path(work) if work else default_work_dir(out_path)
    t0 = time.time()
    timings = {}
    for name, fn in (
        ("import", lambda: run_import(src_dir, work, cfg)),
        ("flatfield", lambda: run_flatfield(work, cfg)),
        ("register", lambda: run_register(work, cfg)),
        ("fuse", lambda: run_fuse(work, out_path, cfg)),
    ):
        ts = time.time()
        log.info("=== %s", name)
        fn()
        timings[name] = round(time.time() - ts, 1)
    log.info("done in %.0fs: %s", time.time() - t0, timings)
    if clean_work:
        for p in ("raw.zarr", flatfield_step.FLATCORR_ZARR):
            shutil.rmtree(work / p, ignore_errors=True)
    return timings
