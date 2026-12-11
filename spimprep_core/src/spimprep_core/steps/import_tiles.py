"""Import: Blaze OME-TIFF z-stacks -> one zarr array (tile, channel, z, y, x).

Work items are (tile, channel, z-slab), interleaved across files so that many
reads are in flight at once, processed by a process pool. Output chunks are
single z-planes (BaSiC fitting samples random planes); the flatfield-apply step
writes 3D chunks for fusion.
"""

from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np
import zarr

from .. import parallel
from ..config import n_workers
from ..io.blaze import read_blaze_layout
from ..io.blaze_tif import BlazeTiff
from ..layout import TileLayout
from ..zarr_utils import create_array

log = logging.getLogger("spimprep")

RAW_ZARR = "raw.zarr"
IMPORT_QC_JSON = "qc/import.json"

_W: dict = {}


def _init_worker(readers, out_path, rescale, z_slab):
    _W.update(readers=readers, out_path=out_path, rescale=rescale, z_slab=z_slab)
    _W["out"] = None


def _import_slab(i_tile: int, ic: int, z0: int) -> int:
    if _W["out"] is None:  # open once per worker process
        _W["out"] = zarr.open_array(_W["out_path"], mode="r+")
    reader = _W["readers"][(i_tile, ic)]
    z1 = min(z0 + _W["z_slab"], reader.nz)
    data = reader.read(z0, z1)
    if _W["rescale"] != 1.0:
        data = (data * np.float32(_W["rescale"])).astype(np.uint16)
    _W["out"][i_tile, ic, z0:z1] = data
    # per-slab statistics for the QC (empty or missing tiles)
    return (
        data.nbytes,
        float(data.sum(dtype=np.float64)),
        int(data.max()) if data.size else 0,
        int(data.size - np.count_nonzero(data)),
        int(data.size),
    )


def tile_stats(layout: TileLayout, tasks: list, results: list) -> dict:
    """Per tile and channel: mean, max and fraction of zero voxels (import)."""
    n_t, n_c = layout.n_tiles, layout.n_channels
    acc = np.zeros((n_t, n_c, 4))  # sum, max, zeros, size
    for (t, c, _), (_, s, mx, nz, n) in zip(tasks, results):
        acc[t, c] += (s, 0, nz, n)
        acc[t, c, 1] = max(acc[t, c, 1], mx)
    n = np.maximum(acc[..., 3], 1)
    return {
        "channels": list(layout.channels),
        "tiles": [
            {
                "index": tile.index,
                "grid": tile.grid,
                "mean": [round(float(v), 2) for v in acc[t, :, 0] / n[t]],
                "max": [int(v) for v in acc[t, :, 1]],
                "zero_fraction": [round(float(v), 5) for v in acc[t, :, 2] / n[t]],
            }
            for t, tile in enumerate(layout.tiles)
        ],
    }


def import_tiles(src_dir, work, cfg: dict) -> TileLayout:
    """Read the tile layout, then import all tiles into WORK/raw.zarr."""
    icfg = cfg["import"]
    if icfg.get("format", "blaze") != "blaze":
        raise NotImplementedError(f"import format {icfg['format']!r}")
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    layout = read_blaze_layout(
        src_dir,
        channels=icfg.get("channels") or None,
        subset_tiles_x=icfg.get("subset_tiles_x") or None,
        subset_tiles_y=icfg.get("subset_tiles_y") or None,
    )
    log.info(
        "%d tiles x %d channels (%s), tile shape %s, spacing %s um",
        layout.n_tiles,
        layout.n_channels,
        ", ".join(layout.channels),
        layout.shape_zyx,
        layout.spacing_um_zyx,
    )
    src = Path(layout.source_dir)
    t0 = time.time()
    readers = {
        (t.index, ic): BlazeTiff(str(src / f))
        for t in layout.tiles
        for ic, f in enumerate(t.files)
    }
    n_fast = sum(r.fast for r in readers.values())
    log.info(
        "opened %d files in %.1fs (fast path %d)",
        len(readers),
        time.time() - t0,
        n_fast,
    )
    nz, ny, nx = layout.shape_zyx
    for r in readers.values():
        if tuple(r.shape) != (nz, ny, nx):
            raise ValueError(f"{r.path}: shape {r.shape}, expected {(nz, ny, nx)}")

    out_path = str(work / RAW_ZARR)
    create_array(
        out_path,
        shape=(layout.n_tiles, layout.n_channels, nz, ny, nx),
        chunks=(1, 1, 1, ny, nx),
    )
    z_slab = int(icfg.get("z_slab", 32))
    tasks = [
        (t, c, z0)
        for z0 in range(0, nz, z_slab)
        for t in range(layout.n_tiles)
        for c in range(layout.n_channels)
    ]
    t0 = time.time()
    results = parallel.run_tasks(
        _import_slab,
        tasks,
        n_workers(cfg),
        initializer=_init_worker,
        initargs=(
            readers,
            out_path,
            float(icfg.get("intensity_rescaling", 1.0)),
            z_slab,
        ),
        label="import",
    )
    dt = time.time() - t0
    total = sum(r[0] for r in results) / 1e9
    log.info("imported %.2f GB in %.1fs (%.2f GB/s)", total, dt, total / max(dt, 1e-9))
    layout.save(work)
    qc = dict(tile_stats(layout, tasks, results), seconds=round(dt, 1), gb=total)
    (work / "qc").mkdir(exist_ok=True)
    (work / IMPORT_QC_JSON).write_text(json.dumps(qc, indent=1))
    return layout
