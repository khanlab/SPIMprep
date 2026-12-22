"""Import: Blaze OME-TIFF z-stacks -> one zarr array (tile, channel, z, y, x).

Work items are (tile, channel, z-slab), interleaved across files so that many
reads are in flight at once, processed by a process pool. The array is sharded:
3D shards (import.shard_zyx, default 256^3, one file each, written whole by one
task) of thin chunks (import.chunk_z planes), so both the random z-planes of the
flatfield fit and the 3D blocks of registration and fusion read little more
than they need.

With import.mode direct there is no copy: the import writes WORK/raw_tiff.json
(io.tiff_tiles), which later steps read as the same array straight from the
source TIFFs, and only reads every tile once for the per-tile statistics of
qc/import.json (same values).
"""

from __future__ import annotations

import json
import logging
import shutil
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import zarr

from .. import parallel
from ..config import n_workers
from ..io.blaze import read_configured_layout
from ..io.blaze_tif import BlazeTiff
from ..io.tiff_tiles import RAW_TIFF, write_descriptor
from ..layout import TileLayout
from ..zarr_utils import create_array

log = logging.getLogger("spimprep")

RAW_ZARR = "raw.zarr"
IMPORT_QC_JSON = "qc/import.json"

_W: dict = {}


def _init_worker(readers, out_path, rescale, z_slab, z_task, saturation=65535):
    _W.update(readers=readers, out_path=out_path, rescale=rescale, z_slab=z_slab)
    _W.update(z_task=z_task, out=None, saturation=saturation)


def _merge_top(top, n_top, value, n) -> tuple[int, int]:
    """Largest value and how many voxels have it, over two sets of voxels."""
    if value > top:
        return value, n
    return top, n_top + (n if value == top else 0)


def _import_slab(i_tile: int, ic: int, z0: int) -> tuple:
    if _W["out"] is None and _W["out_path"]:  # open once per worker process
        _W["out"] = zarr.open_array(_W["out_path"], mode="r+")
    reader = _W["readers"][(i_tile, ic)]
    z1 = min(z0 + _W["z_task"], reader.nz)
    # a task writes whole shards (z_task planes); read them z_slab at a time
    data = None
    n_sat, raw_max, n_raw_max = 0, 0, 0
    for za in range(z0, z1, _W["z_slab"]):
        zb = min(za + _W["z_slab"], z1)
        part = reader.read(za, zb)
        if data is None:
            data = np.empty((z1 - z0,) + part.shape[1:], np.uint16)
        if part.size:  # as acquired, before intensity_rescaling
            top = int(part.max())
            n_top = int(np.count_nonzero(part == top))
            raw_max, n_raw_max = _merge_top(raw_max, n_raw_max, top, n_top)
            if top == _W["saturation"]:
                n_sat += n_top
            elif top > _W["saturation"]:
                n_sat += int(np.count_nonzero(part >= _W["saturation"]))
        if _W["rescale"] != 1.0:
            part = (part * np.float32(_W["rescale"])).astype(np.uint16)
        data[za - z0 : zb - z0] = part
    if _W["out_path"]:  # import.mode direct: statistics only
        _W["out"][i_tile, ic, z0:z1] = data
    # per-slab statistics for the QC (empty or missing tiles, saturation)
    return (
        data.nbytes,
        float(data.sum(dtype=np.float64)),
        int(data.max()) if data.size else 0,
        int(data.size - np.count_nonzero(data)),
        int(data.size),
        n_sat,
        raw_max,
        n_raw_max,
    )


def tile_stats(
    layout: TileLayout, tasks: list, results: list, saturation: int = 65535
) -> dict:
    """Per tile and channel, over all voxels: mean, max and fraction of zeros of
    the imported values; and of the source values (before intensity_rescaling)
    the fraction at or above the camera's maximum (saturation), the maximum
    and the number of voxels that have it. A pile-up at a maximum below
    saturation means that the camera saturates lower than assumed."""
    n_t, n_c = layout.n_tiles, layout.n_channels
    acc = np.zeros((n_t, n_c, 4))  # sum, max, zeros, size
    sat = np.zeros((n_t, n_c))
    top = np.zeros((n_t, n_c, 2), np.int64)  # source maximum, voxels at it
    for (t, c, _), (_, s, mx, nz, n, n_sat, raw_max, n_raw_max) in zip(tasks, results):
        sat[t, c] += n_sat
        top[t, c] = _merge_top(*top[t, c], raw_max, n_raw_max)
        acc[t, c] += (s, 0, nz, n)
        acc[t, c, 1] = max(acc[t, c, 1], mx)
    n = np.maximum(acc[..., 3], 1)
    return {
        "channels": list(layout.channels),
        "saturation_value": int(saturation),
        "tiles": [
            {
                "index": tile.index,
                "grid": tile.grid,
                "mean": [round(float(v), 2) for v in acc[t, :, 0] / n[t]],
                "max": [int(v) for v in acc[t, :, 1]],
                "zero_fraction": [round(float(v), 5) for v in acc[t, :, 2] / n[t]],
                # significant digits, not decimals: a few voxels in 1e9 count
                "saturated_fraction": [float(f"{v:.4g}") for v in sat[t] / n[t]],
                "source_max": [int(v) for v in top[t, :, 0]],
                "source_max_voxels": [int(v) for v in top[t, :, 1]],
            }
            for t, tile in enumerate(layout.tiles)
        ],
    }


def raw_chunking(icfg: dict, shape_zyx) -> tuple[tuple, tuple]:
    """(shard, chunk) zyx shapes of raw.zarr: shards of import.shard_zyx (y/x at
    most the tile size; z at most the tile depth rounded up to whole chunks),
    chunks of import.chunk_z planes of a shard's y/x."""
    want = [max(1, int(v)) for v in icfg.get("shard_zyx") or (256, 256, 256)]
    nz, ny, nx = (int(n) for n in shape_zyx)
    cz = max(1, min(int(icfg.get("chunk_z") or 16), want[0]))
    if want[0] % cz:
        raise ValueError(
            f"import.chunk_z ({cz}) must divide import.shard_zyx z ({want[0]})"
        )
    sz = min(want[0], -(-nz // cz) * cz)
    shard = (sz, min(want[1], ny), min(want[2], nx))
    return shard, (cz, shard[1], shard[2])


def open_stacks(paths: dict, n_threads: int = 32) -> dict:
    """{key: BlazeTiff} of {key: path}, opened in a thread pool: opening reads
    a few small header blocks per file, so it is bound by the storage's latency
    (~0.1 s per file over NFS: a minute for a whole brain, one at a time)."""
    from concurrent.futures import ThreadPoolExecutor

    keys = list(paths)
    if n_threads <= 1 or len(keys) <= 1:
        return {k: BlazeTiff(paths[k]) for k in keys}
    with ThreadPoolExecutor(min(n_threads, len(keys))) as ex:
        stacks = list(ex.map(lambda k: BlazeTiff(paths[k]), keys))
    return dict(zip(keys, stacks))


IMPORT_MODES = ("copy", "direct", "auto")


def import_mode(cfg: dict, src_dir=None) -> str:
    """import.mode as copy or direct. copy: the tiles are copied into
    WORK/raw.zarr; direct: later steps read the source TIFFs in place
    (WORK/raw_tiff.json); auto: direct when the source is on local storage,
    copy when it is on network storage or the storage type is unknown."""
    v = str((cfg.get("import") or {}).get("mode") or "auto").lower()
    if v not in IMPORT_MODES:
        raise ValueError(f"import.mode: {v!r} (one of {', '.join(IMPORT_MODES)})")
    if v != "auto":
        return v
    from .overlap import is_network_path

    net = is_network_path(src_dir) if src_dir is not None else None
    mode = "direct" if net is False else "copy"
    log.info(
        "import.mode auto: source %s -> %s",
        {True: "on network storage", False: "on local storage"}.get(
            net, "storage type unknown"
        ),
        mode,
    )
    return mode


@dataclass
class ImportPlan:
    """An import ready to run: layout, opened source stacks, the created
    raw.zarr and the pool initializer arguments of _import_slab. out_path is
    None with import.mode direct (nothing written; the tasks only compute the
    statistics)."""

    layout: TileLayout
    readers: dict
    out_path: str | None
    shard: tuple
    z_slab: int
    rescale: float
    saturation: int = 65535

    @property
    def initargs(self) -> tuple:
        return (
            self.readers,
            self.out_path,
            self.rescale,
            self.z_slab,
            self.shard[0],
            self.saturation,
        )

    def tasks(self, order: str = "z") -> list:
        """(tile, channel, z0) per shard row of planes. order "z": shard rows
        outermost, so reads are spread over all files; "tile": tile by tile
        (all channels and rows of a tile before the next), so tiles finish one
        after another."""
        nz = self.layout.shape_zyx[0]
        n_t, n_c = self.layout.n_tiles, self.layout.n_channels
        zs = range(0, nz, self.shard[0])
        if order == "tile":
            return [(t, c, z0) for t in range(n_t) for z0 in zs for c in range(n_c)]
        return [(t, c, z0) for z0 in zs for t in range(n_t) for c in range(n_c)]


def plan_import(
    src_dir, work, cfg: dict, mode: str | None = None, info_dir=None
) -> ImportPlan:
    """Read the tile layout, open the source stacks and create WORK/raw.zarr
    (mode copy) or write WORK/raw_tiff.json (mode direct). mode: as
    import_mode(cfg, src_dir) if None. info_dir: see io.blaze."""
    icfg = cfg["import"]
    if icfg.get("format", "blaze") != "blaze":
        raise NotImplementedError(f"import format {icfg['format']!r}")
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    layout = read_configured_layout(src_dir, cfg, info_dir)
    pos = layout.extra["positions"]
    log.info(
        "tile positions from %s: steps %s um, overlaps %s px",
        pos["source"],
        pos["step_um"],
        pos["overlap_px"],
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
    readers = open_stacks(
        {
            (t.index, ic): str(src / f)
            for t in layout.tiles
            for ic, f in enumerate(t.files)
        },
        int(icfg.get("open_threads") or 32),
    )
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

    mode = mode or import_mode(cfg, src_dir)
    shard, chunk = raw_chunking(icfg, (nz, ny, nx))
    rescale = float(icfg.get("intensity_rescaling", 1.0))
    raw_zarr, raw_tiff = work / RAW_ZARR, work / RAW_TIFF
    if mode == "direct":
        # a raw.zarr left by an earlier copy import would be read instead
        shutil.rmtree(raw_zarr, ignore_errors=True)
        write_descriptor(
            raw_tiff, readers, layout.n_tiles, layout.n_channels, shard, chunk, rescale
        )
        log.info(
            "import.mode direct: later steps read the source TIFFs in place (%s; "
            "chunks %s, shards %s zyx, as raw.zarr); reading the tiles once for "
            "the import statistics",
            raw_tiff.name,
            list(chunk),
            list(shard),
        )
        out_path = None
    else:
        raw_tiff.unlink(missing_ok=True)
        out_path = str(raw_zarr)
        create_array(
            out_path,
            shape=(layout.n_tiles, layout.n_channels, nz, ny, nx),
            chunks=(1, 1) + chunk,
            shards=(1, 1) + shard,
        )
        log.info("raw.zarr shards %s, chunks %s (zyx)", list(shard), list(chunk))
    return ImportPlan(
        layout=layout,
        readers=readers,
        out_path=out_path,
        shard=shard,
        z_slab=int(icfg.get("z_slab", 32)),
        rescale=rescale,
        saturation=int(icfg.get("saturation_value") or 65535),
    )


def finish_import(
    work,
    layout: TileLayout,
    tasks,
    results,
    seconds: float,
    saturation: int = 65535,
) -> dict:
    """Log the import rate, save layout.json and qc/import.json."""
    work = Path(work)
    total = sum(r[0] for r in results) / 1e9
    direct = (work / RAW_TIFF).exists()
    log.info(
        "%s %.2f GB in %.1fs (%.2f GB/s)",
        "read (statistics only, import.mode direct)" if direct else "imported",
        total,
        seconds,
        total / max(seconds, 1e-9),
    )
    layout.save(work)
    qc = dict(
        tile_stats(layout, tasks, results, saturation),
        seconds=round(seconds, 1),
        gb=total,
    )
    qc["mode"] = "direct" if direct else "copy"
    qc["positions"] = layout.extra.get("positions")
    (work / "qc").mkdir(exist_ok=True)
    (work / IMPORT_QC_JSON).write_text(json.dumps(qc, indent=1))
    return qc


def import_tiles(src_dir, work, cfg: dict, info_dir=None) -> TileLayout:
    """Read the tile layout, then import all tiles into WORK/raw.zarr."""
    plan = plan_import(src_dir, work, cfg, info_dir=info_dir)
    tasks = plan.tasks("z")
    t0 = time.time()
    results = parallel.run_tasks(
        _import_slab,
        tasks,
        n_workers(cfg),
        initializer=_init_worker,
        initargs=plan.initargs,
        label="import",
        unit="tile slabs",
    )
    finish_import(work, plan.layout, tasks, results, time.time() - t0, plan.saturation)
    return plan.layout
