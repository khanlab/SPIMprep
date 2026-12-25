"""Fusion of the registered tiles into a multiscale OME-Zarr."""

from __future__ import annotations

import json
import logging
from pathlib import Path

from ..config import n_workers
from ..io.omezarr import finalize_ome_zarr
from ..layout import TileLayout
from ..stitching import get_backend
from . import even_blur
from . import gains as tile_gains
from .register import AFFINES_NPZ, load_affines, tileset

log = logging.getLogger("spimprep")

# optional ([channels,] tiles, tile columns) array: blending weights along x per tile, on top
# of the usual ones (translation fusion only), e.g. to prefer the sharper of two
# overlapping tiles
X_WEIGHTS_NPY = "x_weights.npy"


def fuse(work, out_path, cfg: dict) -> dict:
    work = Path(work)
    layout = TileLayout.load(work)
    gains_npz = work / tile_gains.GAINS_NPZ
    use_gains = (
        cfg["intensity_normalization"].get("enabled", True) and gains_npz.exists()
    )
    even_tiles, x_weights = even_blur.fusion_inputs(work, cfg)
    tiles = tileset(
        work,
        cfg,
        layout,
        gains_npz=gains_npz if use_gains else None,
        raw=even_tiles,
    )
    if (work / AFFINES_NPZ).exists():
        affines = load_affines(work / AFFINES_NPZ, layout.n_tiles)
    else:
        log.warning("no %s in %s: fusing at stage positions", AFFINES_NPZ, work)
        affines = None
    if use_gains:
        log.info("applying tile gains from %s", gains_npz)
    fopts = dict(
        cfg["fusion"],
        ngff_version=cfg["ome_zarr"].get("ngff_version", "0.4"),
        output_compressor=cfg["ome_zarr"].get("compressor"),
    )
    if x_weights is None and (work / X_WEIGHTS_NPY).exists():
        x_weights = str(work / X_WEIGHTS_NPY)
    if x_weights is not None:
        fopts["x_weights"] = x_weights
    backend = get_backend(cfg["registration"].get("backend", "multiview-stitcher"))
    stats = backend.fuse(tiles, affines, str(out_path), fopts, n_workers(cfg))
    finalize_ome_zarr(out_path, layout.channels, cfg["ome_zarr"])
    (work / "qc").mkdir(exist_ok=True)
    (work / "qc" / "fusionstats.json").write_text(json.dumps(stats, indent=1))
    log.info("wrote %s", out_path)
    return stats
