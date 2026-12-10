"""Profile multiview-stitcher block fusion in one process.

    python -m spimprep_core.profiling.fuse_profile WORK --backend numpy \
        --blocks 8 --roi z=800:1056 --out prof.json

Builds the same tiles/sims as ``spimprep fuse`` (gains included), picks blocks
from the middle of the ROI, and times each phase of a block with cProfile:
reading/decoding input chunks, resampling (affine_transform), blending weights,
and writing the output chunk. Prints the top functions and writes a JSON
summary.
"""

from __future__ import annotations

import argparse
import cProfile
import io
import json
import pstats
import tempfile
import time
from pathlib import Path

import numpy as np

# (label, substrings of "file:function" in the profile); first match wins,
# measured as cumulative time of the outermost matching frame
PHASES = [
    ("zarr_read", ["zarr/core/array.py:_get_selection", "zarr/api"]),
    ("zarr_write", ["dask/array/core.py:to_zarr", "store_chunk"]),
    ("resample", ["ndimage/_interpolation.py:affine_transform"]),
    ("weights", ["weights.py:get_blending_weights"]),
]


def parse_roi(items):
    roi = {}
    for it in items or []:
        d, rng = it.split("=")
        a, b = rng.split(":")
        roi[d] = [int(a) if a else 0, int(b) if b else None]
    return roi


def load(work, cfg_overrides=None):
    from .. import config as config_mod
    from ..layout import TileLayout
    from ..steps import gains as tile_gains
    from ..steps.register import AFFINES_NPZ, load_affines, tileset

    work = Path(work)
    cfg = config_mod.load(
        work, overrides=dict(config_mod.parse_set(e) for e in cfg_overrides or [])
    )
    layout = TileLayout.load(work)
    gains_npz = work / tile_gains.GAINS_NPZ
    use_gains = cfg["intensity_normalization"].get("enabled", True) and (
        gains_npz.exists()
    )
    tiles = tileset(work, cfg, layout, gains_npz=gains_npz if use_gains else None)
    affines = load_affines(work / AFFINES_NPZ, layout.n_tiles)
    return cfg, tiles, affines


def phase_times(stats: pstats.Stats) -> dict:
    out = {}
    for label, keys in PHASES:
        best = 0.0
        for (fn, _line, func), (_cc, _nc, _tt, ct, _callers) in stats.stats.items():
            name = f"{fn}:{func}"
            if any(k in name for k in keys):
                best = max(best, ct)
        out[label] = round(best, 3)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("work")
    ap.add_argument("--backend", default="numpy", choices=["numpy", "cupy"])
    ap.add_argument("--blocks", type=int, default=8, help="blocks to fuse")
    ap.add_argument("--roi", nargs="*", help="dim=start:stop in output voxels")
    ap.add_argument("--chunk", type=int, default=256, help="output chunk edge")
    ap.add_argument("--set", nargs="*", default=[], help="config key=value")
    ap.add_argument("--out", help="JSON summary")
    ap.add_argument("--pstats", help="save raw cProfile stats here")
    ap.add_argument("--top", type=int, default=35)
    ap.add_argument(
        "--full-matrix",
        action="store_true",
        help="do not use the diagonal (1-D matrix) resampling path",
    )
    ap.add_argument(
        "--no-tile-filter",
        action="store_true",
        help="fuse each block over all tiles (multiview-stitcher default)",
    )
    a = ap.parse_args(argv)

    import dask
    from multiview_stitcher import fusion

    from ..stitching import _fusion_pool
    from ..stitching.mvstitcher import (
        REGISTERED_KEY,
        build_sims,
        crop_stack_properties,
        fused_stack_properties,
    )

    if a.backend == "cupy":
        from ..stitching.gpu_utils import preload_pip_cuda_libs

        preload_pip_cuda_libs()
    else:
        _fusion_pool.disable_cupy_clear()
    _fusion_pool.quiet_warnings()
    if not a.full_matrix:
        _fusion_pool.use_diagonal_resampling()
    dask.config.set(scheduler="single-threaded")

    t0 = time.time()
    cfg, tiles, affines = load(a.work, a.set)
    sims = build_sims(tiles, affines)
    osp = crop_stack_properties(fused_stack_properties(sims), parse_roi(a.roi))
    t_setup = time.time() - t0
    chunk = {d: a.chunk for d in ("z", "y", "x")}

    tmp = tempfile.mkdtemp(prefix="fuseprof-")
    info = fusion.prepare_block_fusion(
        str(Path(tmp) / "out.zarr"),
        fuse_kwargs=dict(
            images=sims,
            transform_key=REGISTERED_KEY,
            output_stack_properties=osp,
            output_chunksize=chunk,
            backend=a.backend,
        ),
        verbose=False,
    )
    func, nblocks = info["func"], info["nblocks"]
    if not a.no_tile_filter:
        bboxes = _fusion_pool.tile_bboxes(
            tiles.origins,
            tiles.spacing,
            [tiles.data.shape[-3:]] * tiles.n_tiles,
            affines,
        )
        func = _fusion_pool.TileFilteredFuseChunk(func, bboxes)
    # blocks around the centre of the ROI, all channels
    c = [n // 2 for n in nblocks]
    ids = []
    rng = np.random.default_rng(0)
    while len(ids) < a.blocks:
        b = tuple(
            [int(rng.integers(nblocks[0]))]
            + [
                int(np.clip(c[i] + rng.integers(-2, 3), 0, nblocks[i] - 1))
                for i in range(1, len(nblocks))
            ]
        )
        if b not in ids:
            ids.append(b)

    # warm-up (imports, cupy kernels) outside the profile
    func(ids[0])
    per_block = []
    prof = cProfile.Profile()
    for b in ids:
        tb = time.time()
        prof.enable()
        func(b)
        prof.disable()
        per_block.append(time.time() - tb)

    st = pstats.Stats(prof)
    if a.pstats:
        st.dump_stats(a.pstats)
    s = io.StringIO()
    pstats.Stats(prof, stream=s).sort_stats("cumulative").print_stats(a.top)
    s2 = io.StringIO()
    pstats.Stats(prof, stream=s2).sort_stats("tottime").print_stats(a.top)
    print(s.getvalue())
    print(s2.getvalue())

    total = float(np.sum(per_block))
    ph = phase_times(st)
    summary = {
        "work": str(a.work),
        "backend": a.backend,
        "n_tiles": tiles.n_tiles,
        "tile_filter": not a.no_tile_filter,
        "tiles_per_block": (
            None if a.no_tile_filter else float(np.mean(func.n_selected))
        ),
        "chunk": a.chunk,
        "roi_shape": {d: int(v) for d, v in osp["shape"].items()},
        "nblocks": [int(n) for n in nblocks],
        "blocks": [list(b) for b in ids],
        "setup_s": round(t_setup, 1),
        "block_s": [round(t, 3) for t in per_block],
        "mean_block_s": round(total / len(ids), 3),
        "mvox_per_s_one_proc": round(a.chunk**3 * len(ids) / total / 1e6, 2),
        "phases_total_s": ph,
        "phases_frac": {k: round(v / total, 3) for k, v in ph.items()},
    }
    print(json.dumps(summary, indent=1))
    if a.out:
        Path(a.out).write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
