"""EXPERIMENTAL, off by default (even_blur.enabled): give the whole mosaic one z blur.

A light sheet widens across the tile, so one side of every tile is blurrier along z.
The ``evenblur`` package measures this from the tiles themselves; here its correction
is applied to the raw tiles, between registration and fusion:

  WORK/even_blur/raw.zarr       corrected raw tiles, read by the fusion instead of the
                                imported ones (flatfield and gains applied on read)
  WORK/even_blur/x_weights.npy  blending weights (channels, tiles, tile columns) that
                                keep the sharper of two overlapping tiles
  WORK/qc/evenblur.json         what was measured and done, per channel

A channel that can't be calibrated is copied unchanged. Registration, gains and QC
always use the imported tiles.
"""

from __future__ import annotations

import json
import logging
import shutil
from functools import partial
from pathlib import Path

import numpy as np

from .. import parallel
from ..config import n_workers
from ..layout import TileLayout
from ..tiles import open_raw, raw_path
from ..zarr_utils import create_array

log = logging.getLogger("spimprep")

EVEN_DIR = "even_blur"
EVEN_ZARR = f"{EVEN_DIR}/raw.zarr"
EVEN_WEIGHTS = f"{EVEN_DIR}/x_weights.npy"
EVEN_JSON = "qc/evenblur.json"
STRIP = 256  # rows of a tile corrected at a time, over its whole depth
_STATE: dict = {}


def enabled(cfg: dict) -> bool:
    return bool((cfg.get("even_blur") or {}).get("enabled", False))


def check(cfg: dict) -> None:
    """Raise if the settings or this installation can't do it."""
    try:
        import evenblur.mosaic  # noqa: F401
    except ImportError as e:
        raise RuntimeError(
            f"even_blur.enabled needs the evenblur package, which is not installed ({e})"
        ) from e
    if cfg["flatfield"].get("write_corrected"):
        raise ValueError("even_blur can't be used with flatfield.write_corrected")
    if cfg["fusion"].get("method", "auto") == "multiview-stitcher":
        raise ValueError("even_blur needs translation fusion (fusion.method)")
    if cfg["import"].get("subset_tiles_x"):
        raise ValueError(
            "even_blur needs all tiles along x (import.subset_tiles_x is set)"
        )


def _grid(layout: TileLayout) -> tuple:
    """(row, column) of each tile, counted along +y and +x of the image, and the step
    between columns of tiles in voxels."""
    out, steps = [], []
    for axis, k in ((1, 0), (2, 1)):
        index = np.array([int(t.grid[k]) for t in layout.tiles])
        at = layout.origins()[:, axis]
        values = np.unique(index)
        centres = np.array([np.median(at[index == v]) for v in values])
        order = np.argsort(np.argsort(centres))
        out.append(order[np.searchsorted(values, index)])
        gaps = np.diff(np.sort(centres))
        steps.append(float(np.median(gaps)) if len(gaps) else 0.0)
    return out[0], out[1], int(round(steps[1] / layout.spacing()[2]))


def _init(raw, out, plans, cols):
    _STATE.update(raw=open_raw(raw), out=str(out), plans=plans, cols=cols)


def _correct(i, c, y0, y1):
    import zarr
    from evenblur.mosaic import correct_strip

    v = np.asarray(_STATE["raw"][i, c, :, y0:y1])
    plan = _STATE["plans"][c]
    if plan.ok:
        v = correct_strip(v, plan, int(_STATE["cols"][i]), (i, y0, 11))
    zarr.open_array(_STATE["out"], mode="r+")[i, c, :, y0:y1] = v


def even_blur(work, cfg: dict) -> dict:
    check(cfg)
    from evenblur import mosaic

    work, ecfg = Path(work), cfg["even_blur"]
    shutil.rmtree(work / EVEN_DIR, ignore_errors=True)
    (work / EVEN_JSON).unlink(missing_ok=True)
    layout = TileLayout.load(work)
    raw = str(raw_path(work))
    shape = open_raw(raw).shape
    rows, cols, step = _grid(layout)
    n = ecfg.get("workers", "auto")
    # a strip needs about 10 GB for tiles of 2000 planes
    n = min(n_workers(cfg), 24) if n in (None, "auto") else int(n)
    log.warning("even_blur is experimental: compare with a run without it")
    opts = mosaic.MosaicOptions(**(ecfg.get("options") or {}))
    plans = mosaic.plan_mosaic(
        partial(open_raw, raw),
        rows,
        cols,
        layout.spacing(),
        step,
        workers=n,
        opts=opts,
        context=parallel.mp_context(),
    )
    for p, name in zip(plans, layout.channels):
        if not ecfg.get("sharpen", True):
            p.sharpen = 0.0
        if p.ok:
            log.info(
                "%s: every column to %.1f um along z (strength %.2f)%s",
                name,
                p.target,
                p.strength,
                ", then sharpened" if p.sharpen > 0 else "",
            )
        else:
            log.warning("%s is left as it is: %s", name, p.reason)
    if any(p.ok for p in plans):
        shard = [256, 256, 256]
        create_array(
            work / EVEN_ZARR,
            shape,
            [1, 1, 16, 256, 256],
            compressor_spec=cfg["flatfield"].get("compressor"),
            shards=[1, 1] + shard,
        )
        weights = np.ones((shape[1], shape[0], shape[4]), np.float32)
        for c, p in enumerate(plans):
            if p.ok:
                weights[c] = p.weights[cols]
        np.save(work / EVEN_WEIGHTS, weights)
        parallel.run_tasks(
            _correct,
            [
                (i, c, y, min(y + STRIP, shape[3]))
                for i in range(shape[0])
                for c in range(shape[1])
                for y in range(0, shape[3], STRIP)
            ],
            n,
            _init,
            (raw, work / EVEN_ZARR, plans, cols),
            label="even blur",
            unit="strips",
        )
    record = {
        "experimental": True,
        "applied": any(p.ok for p in plans),
        "step_px": step,
        "channels": [
            dict(p.record(), name=name) for p, name in zip(plans, layout.channels)
        ],
    }
    # last: the fusion takes it as the sign that this step is complete
    (work / EVEN_JSON).parent.mkdir(exist_ok=True)
    (work / EVEN_JSON).write_text(json.dumps(record))
    return record


def fusion_inputs(work, cfg: dict) -> tuple:
    """(tiles, blending weights) for the fusion: paths, or None for the usual ones."""
    if not enabled(cfg):
        return None, None
    work = Path(work)
    if not (work / EVEN_JSON).exists():
        raise RuntimeError(
            f"even_blur.enabled is set but {work} has no {EVEN_JSON}: run "
            "`spimprep even-blur WORK` first (after `spimprep register`)"
        )
    if not json.loads((work / EVEN_JSON).read_text())["applied"]:
        return None, None
    return str(work / EVEN_ZARR), str(work / EVEN_WEIGHTS)
