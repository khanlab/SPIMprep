"""multiview-stitcher backend (registration + chunked fusion to OME-Zarr).

Fusion runs output blocks in a persistent process pool. multiview-stitcher's
fuse() calls batch_func(fuse_chunk, block_ids) with the same fuse_chunk for
every batch; fuse_chunk carries every tile's dask graph (~18 MB pickled for 76
tiles), so it is given to each worker once through the pool initializer and
only block ids are sent afterwards.
"""

from __future__ import annotations

import logging
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from .. import parallel
from . import _fusion_pool
from .base import RegistrationResult, StitchBackend, TileSet, register_backend

log = logging.getLogger("spimprep")

METADATA_KEY = "affine_metadata"
REGISTERED_KEY = "affine_registered"


def _sim(tiles: TileSet, i: int, apply_gains=True, cached=False):
    from multiview_stitcher import io
    from multiview_stitcher import spatial_image_utils as si_utils

    o = tiles.origins[i]
    s = tiles.spacing
    return si_utils.get_sim_from_array(
        tiles.tile(i, apply_gains=apply_gains, cached=cached),
        dims=["c", "z", "y", "x"],
        scale={"z": float(s[0]), "y": float(s[1]), "x": float(s[2])},
        translation={"z": float(o[0]), "y": float(o[1]), "x": float(o[2])},
        c_coords=list(tiles.channels),
        transform_key=io.METADATA_TRANSFORM_KEY,
    )


def build_sims(tiles: TileSet, affines=None, cached=False):
    """Spatial images with the stage translation (affine_metadata) and the
    registration affine (affine_registered; identity if affines is None).
    cached: read tile chunks through the per-process chunk cache."""
    from multiview_stitcher import param_utils
    from multiview_stitcher import spatial_image_utils as si_utils

    sims = []
    for i in range(tiles.n_tiles):
        sim = _sim(tiles, i, cached=cached)
        A = np.eye(4) if affines is None else np.asarray(affines[i])
        si_utils.set_sim_affine(
            sim, param_utils.affine_to_xaffine(A), transform_key=REGISTERED_KEY
        )
        sims.append(sim)
    return sims


def crop_stack_properties(osp, roi):
    """Restrict output stack properties to roi = {dim: [start, stop]} in output
    voxels (None or missing dims: whole extent). For tests and benchmarks."""
    if not roi:
        return osp
    osp = {k: dict(v) if isinstance(v, dict) else v for k, v in osp.items()}
    for d, (start, stop) in roi.items():
        n = int(osp["shape"][d])
        start = max(0, min(n, int(start)))
        stop = n if stop is None else max(start + 1, min(n, int(stop)))
        osp["origin"][d] = osp["origin"][d] + start * osp["spacing"][d]
        osp["shape"][d] = stop - start
    return osp


def fused_stack_properties(sims):
    """Union of the tiles at stage positions, at the tile spacing."""
    from multiview_stitcher import fusion
    from multiview_stitcher import spatial_image_utils as si_utils

    return fusion.calc_fusion_stack_properties(
        sims,
        params=[
            si_utils.get_affine_from_sim(s, transform_key=METADATA_KEY) for s in sims
        ],
        spacing=si_utils.get_spacing_from_sim(sims[0]),
        mode="union",
    )


def cupy_usable() -> tuple[bool, str]:
    """Check for a usable GPU in a subprocess (initialising CUDA here would
    break forked workers)."""
    try:
        import cupy  # noqa: F401
    except Exception as e:  # noqa: BLE001
        return False, f"cupy not importable ({e.__class__.__name__})"
    check = subprocess.run(
        [
            sys.executable,
            "-c",
            "import cupy; assert cupy.cuda.runtime.getDeviceCount() > 0",
        ],
        capture_output=True,
        text=True,
    )
    if check.returncode != 0:
        err = (check.stderr.strip().splitlines() or ["unknown error"])[-1]
        return False, err
    return True, ""


class MultiviewStitcherBackend(StitchBackend):
    name = "multiview-stitcher"

    # ------------------------------------------------------------------
    def register(self, tiles, reg_channel, include, opts) -> RegistrationResult:
        import dask
        from multiview_stitcher import msi_utils, registration

        msims = [
            msi_utils.get_msim_from_sim(_sim(tiles, i)) for i in range(tiles.n_tiles)
        ]
        sel = [i for i in range(tiles.n_tiles) if include[i]]
        reg_opts = {
            k: v
            for k, v in opts.items()
            if k
            not in (
                "backend",
                "exclude_background_tiles",
                "exclude_background_min_tiles",
                "quality_threshold",
                "n_parallel_pairwise_regs",
            )
        }
        if "registration_binning" in reg_opts:
            reg_opts["registration_binning"] = {
                k: int(v) for k, v in reg_opts["registration_binning"].items()
            }
        t0 = time.time()
        with dask.config.set(scheduler="threads"):
            registration.register(
                [msims[i] for i in sel],
                reg_channel_index=int(reg_channel),
                transform_key=METADATA_KEY,
                new_transform_key=REGISTERED_KEY,
                pre_registration_pruning_method="keep_axis_aligned",
                post_registration_do_quality_filter=True,
                post_registration_quality_threshold=float(
                    opts.get("quality_threshold", 0.6)
                ),
                n_parallel_pairwise_regs=int(opts.get("n_parallel_pairwise_regs", 64)),
                return_dict=True,
                **reg_opts,
            )
        affines = np.stack(
            [
                (
                    np.asarray(
                        msi_utils.get_transform_from_msim(
                            msims[i], transform_key=REGISTERED_KEY
                        )[0]
                    )
                    if include[i]
                    else np.eye(4)
                )
                for i in range(tiles.n_tiles)
            ]
        )
        return RegistrationResult(
            affines=affines,
            info={"seconds": round(time.time() - t0, 1), "n_registered": len(sel)},
        )

    # ------------------------------------------------------------------
    def fuse(self, tiles, affines, out_path, opts, n_workers) -> dict:
        import dask
        from multiview_stitcher import fusion

        backend = opts.get("backend", "auto")
        if backend in ("auto", "cupy"):
            ok, why = cupy_usable()
            if not ok:
                if backend == "cupy":
                    log.warning("cupy/GPU not usable (%s), using numpy", why)
                backend = "numpy"
            else:
                backend = "cupy"
        nw = opts.get("n_workers", "auto")
        if nw in (None, "auto"):
            nw = 32 if backend == "cupy" else n_workers
        n_workers = int(nw)
        if backend == "cupy":
            from .gpu_utils import preload_pip_cuda_libs

            preload_pip_cuda_libs()
        else:
            _fusion_pool.disable_cupy_clear()
        dispatch = opts.get("dispatch", "initializer")
        diag = bool(opts.get("diagonal_resampling", True))
        tile_filter = bool(opts.get("tile_filter", True))
        cache_mb = opts.get("chunk_cache_mb", "auto")
        if cache_mb in (None, "auto"):
            # GPU fusion is bound by CPU-side reads (decode + gains) and gains
            # ~1.3x from the cache; numpy fusion is bound by resampling and
            # loses from the extra memory (whole-brain slab benchmark, #80)
            cache_mb = 1024 if backend == "cupy" else 0
        cache_mb = float(cache_mb)
        block_run = opts.get("block_run", "auto")
        if block_run in (None, "auto"):
            block_run = 4 if cache_mb > 0 else 1
        block_run = max(1, int(block_run))
        chunk = opts.get("output_chunksize") or {"z": 256, "y": 256, "x": 256}
        output_chunksize = {d: int(chunk[d]) for d in ("z", "y", "x")}

        dask.config.set(scheduler="single-threaded")
        _fusion_pool.quiet_warnings()
        sims = build_sims(tiles, affines, cached=cache_mb > 0)
        osp = crop_stack_properties(fused_stack_properties(sims), opts.get("roi"))
        log.info(
            "fused volume: shape %s, spacing %s um",
            dict(osp["shape"]),
            dict(osp["spacing"]),
        )

        state = {"executor": None, "func": None, "batches": [], "pool_s": 0.0}
        bboxes = _fusion_pool.tile_bboxes(
            tiles.origins,
            tiles.spacing,
            [tiles.data.shape[-3:]] * tiles.n_tiles,
            np.eye(4)[None].repeat(tiles.n_tiles, 0) if affines is None else affines,
        )

        def start_pool(func):
            tp = time.time()
            wfunc = func
            if tile_filter:
                wfunc = _fusion_pool.TileFilteredFuseChunk(func, bboxes)
                kw = func.keywords
                grid = [kw["ns_shape"][d] for d in kw["nsdims"]] + [
                    -(-n // c) for n, c in zip(wfunc.shape, wfunc.chunk)
                ]
                n_sel = [len(wfunc.tiles_for_block(b)) for b in np.ndindex(*grid)]
                state["tiles_per_block"] = round(float(np.mean(n_sel)), 2)
                state["empty_blocks"] = int(np.sum(np.asarray(n_sel) == 0))
            if n_workers <= 1:
                _fusion_pool.init(wfunc, backend, diag, cache_mb)
                state["executor"] = ThreadPoolExecutor(1)
            elif dispatch == "initializer":
                state["executor"] = parallel.pool(
                    n_workers,
                    initializer=_fusion_pool.init,
                    initargs=(wfunc, backend, diag, cache_mb),
                )
            else:
                state["executor"] = parallel.pool(
                    n_workers,
                    initializer=_fusion_pool.init,
                    initargs=(None, backend, diag, cache_mb),
                )
            list(state["executor"].map(_fusion_pool.noop, range(max(1, n_workers))))
            state["func"] = func
            state["pool_s"] = time.time() - tp
            log.info(
                "fusion pool (%d workers, %s) ready in %.1fs",
                n_workers,
                parallel.start_method(),
                state["pool_s"],
            )

        def batch_func(func, block_ids):
            if state["executor"] is None:
                start_pool(func)
            tb = time.time()
            if dispatch == "per_task" or func is not state["func"]:
                # pyramid levels (or per-task dispatch): pickle func per task
                list(state["executor"].map(func, block_ids))
            else:
                list(
                    state["executor"].map(
                        _fusion_pool.run, block_ids, chunksize=block_run
                    )
                )
            level = 0 if func is state["func"] else 1
            state["batches"].append((len(block_ids), time.time() - tb, level))

        t0 = time.time()
        try:
            fusion.fuse(
                sims,
                transform_key=REGISTERED_KEY,
                output_stack_properties=osp,
                output_chunksize=output_chunksize,
                backend=backend,
                output_zarr_url=str(out_path),
                zarr_options={
                    "ome_zarr": True,
                    "ngff_version": str(opts.get("ngff_version", "0.4")),
                },
                batch_options={
                    "batch_func": batch_func,
                    "n_batch": max(1, n_workers) * 8,
                },
            )
            if state["executor"] is not None:
                # from the workers: what they actually ran (sampled once per
                # call; several calls may land on one worker)
                n = max(1, n_workers)
                ws = list(state["executor"].map(_fusion_pool.worker_stats, range(n)))
                state["worker"] = {
                    "pids": len({w["pid"] for w in ws}),
                    "tile_filtered_blocks": int(sum(w["filtered_blocks"] for w in ws)),
                    "chunk_cache_hits": int(sum(w["hits"] for w in ws)),
                    "chunk_cache_misses": int(sum(w["misses"] for w in ws)),
                }
        finally:
            if state["executor"] is not None:
                state["executor"].shutdown()
        elapsed = time.time() - t0
        shape = [int(osp["shape"][d]) for d in ("z", "y", "x")]
        n_vox = int(len(tiles.channels) * np.prod(shape))
        stats = {
            "backend": backend,
            "n_workers": n_workers,
            "dispatch": dispatch,
            "diagonal_resampling": diag,
            "tile_filter": tile_filter,
            "chunk_cache_mb": cache_mb,
            "block_run": block_run,
            "worker_stats": state.get("worker"),
            "tiles_per_block": state.get("tiles_per_block"),
            "empty_blocks": state.get("empty_blocks"),
            "start_method": parallel.start_method(),
            "n_tiles": tiles.n_tiles,
            "output_shape_czyx": [len(tiles.channels)] + shape,
            "output_chunksize_zyx": [output_chunksize[d] for d in ("z", "y", "x")],
            "n_blocks": int(sum(n for n, _, _ in state["batches"])),
            "seconds": round(elapsed, 1),
            "pool_start_s": round(state["pool_s"], 1),
            "level0_s": round(sum(t for _, t, lv in state["batches"] if lv == 0), 1),
            "pyramid_s": round(sum(t for _, t, lv in state["batches"] if lv), 1),
            "mvox_per_s": round(n_vox / max(elapsed, 1e-9) / 1e6, 2),
        }
        log.info("fusion (%s, %d workers) took %.1fs", backend, n_workers, elapsed)
        return stats


register_backend(MultiviewStitcherBackend.name, MultiviewStitcherBackend)
