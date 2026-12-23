"""multiview-stitcher backend (registration + chunked fusion to OME-Zarr).

Fusion runs output blocks in a persistent process pool. multiview-stitcher's
fuse() calls batch_func(fuse_chunk, block_ids) with the same fuse_chunk for
every batch; fuse_chunk carries every tile's dask graph (~18 MB pickled for 76
tiles), so it is given to each worker once through the pool initializer and
only block ids are sent afterwards.
"""

from __future__ import annotations

import itertools
import logging
import math
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from .. import events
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


def _scalar(v) -> float | None:
    try:
        a = np.asarray(v, float)
        return float(np.nanmin(a)) if a.size and np.isfinite(a).any() else None
    except (TypeError, ValueError):
        return None


def pair_metrics(reg_out, graph_before_filter, sel) -> list:
    """Per registration pair (tile indices a < b): quality, whether it passed
    the quality filter and its residual after the global resolution (um).
    sel maps multiview-stitcher's view indices to tile indices."""
    kept_graph = reg_out["pairwise_registration"]["graph"]
    metrics = reg_out["groupwise_resolution"].get("metrics") or {}
    res = metrics.get("edge_residuals") or {}
    if res and all(isinstance(v, dict) for v in res.values()):
        res = next(iter(res.values()))  # first (only) time point
    res = {tuple(sorted(k)): v for k, v in res.items()}
    g = graph_before_filter if graph_before_filter is not None else kept_graph
    pairs = []
    for u, v in sorted(tuple(sorted(e)) for e in g.edges()):
        q = g.get_edge_data(u, v).get("quality")
        r = res.get((u, v))
        a, b = sorted((int(sel[u]), int(sel[v])))
        pairs.append(
            {
                "a": a,
                "b": b,
                "quality": _scalar(q),
                "kept": bool(kept_graph.has_edge(u, v)),
                "residual_um": _scalar(r) if r is not None else None,
            }
        )
    return pairs


def candidate_pairs(msims, transform_key, overlap_tolerance=None) -> list:
    """The view pairs multiview-stitcher's adjacency graph would test for
    overlap (every view within the largest view diameter, in the same order),
    minus those whose world bounding boxes don't intersect: those can't overlap,
    so the graph built from this list is the same, edge order included.

    Without it, multiview-stitcher computes an exact polytope intersection
    (a linear program and a Qhull call, as one dask task) for every candidate:
    long z-stacks are ~8 mm across, so that is nearly all pairs (~23k for 152
    tiles, ~2 min) for ~470 that overlap."""
    from multiview_stitcher import msi_utils, mv_graph
    from multiview_stitcher import spatial_image_utils as si_utils
    from scipy.spatial import cKDTree

    sims = [msi_utils.get_sim_from_msim(m) for m in msims]
    sdims = si_utils.get_spatial_dims_from_sim(sims[0])
    nsdims = si_utils.get_nonspatial_dims_from_sim(sims[0])
    if len(nsdims):
        sims = [
            si_utils.sim_sel_coords(sim, {d: sim.coords[d][0] for d in nsdims})
            for sim in sims
        ]
    props = [
        si_utils.get_stack_properties_from_sim(sim, transform_key=transform_key)
        for sim in sims
    ]
    if overlap_tolerance is not None:
        props = [si_utils.extend_stack_props(sp, overlap_tolerance) for sp in props]
    centers = np.array(
        [si_utils.get_center_of_sim(sim, transform_key=transform_key) for sim in sims]
    )
    diameter = max(
        np.linalg.norm([sp["shape"][d] * sp["spacing"][d] for d in sdims])
        for sp in props
    )
    verts = [mv_graph.get_vertices_from_stack_props(sp) for sp in props]
    lo = np.array([v.min(0) for v in verts])
    hi = np.array([v.max(0) for v in verts])
    tree = cKDTree(centers)
    pairs = []
    for i in range(len(msims)):
        for j in tree.query_ball_point(centers[i], diameter + 1):
            if i == j:
                continue
            if np.any(lo[i] > hi[j]) or np.any(lo[j] > hi[i]):
                continue  # boxes apart: no overlap
            pairs.append((i, j))
    return pairs


_NOT_MVS_OPTS = (
    "backend",
    "exclude_background_tiles",
    "exclude_background_min_tiles",
    "quality_threshold",
    "n_parallel_pairwise_regs",
    "min_overlap_px",
)


def split_narrow_pairs(tiles: TileSet, pairs, min_overlap_px) -> tuple:
    """(pairs to register, narrow pairs) of pairs of tile indices: narrow ones
    overlap at the stage positions by less than min_overlap_px in-plane pixels
    in y or x. narrow: {(a, b): overlap in px}, a < b."""
    lim = float(min_overlap_px or 0)
    size = np.array(tiles.data.shape[-2:], float)
    pos = np.asarray(tiles.origins, float)[:, 1:] / np.asarray(tiles.spacing)[1:]
    keep, narrow = [], {}
    for a, b in pairs:
        ov = float((size - np.abs(pos[a] - pos[b])).min())
        if ov < lim - 1e-6:
            narrow[tuple(sorted((int(a), int(b))))] = round(ov, 1)
        else:
            keep.append((a, b))
    return keep, narrow


def face_pairs(tiles: TileSet, pairs) -> list:
    """The pairs offset along one in-plane axis only (not diagonal)."""
    size = np.array(tiles.data.shape[-2:], float)
    pos = np.asarray(tiles.origins, float)[:, 1:] / np.asarray(tiles.spacing)[1:]
    return [(a, b) for a, b in pairs if (np.abs(pos[a] - pos[b]) / size).min() < 0.5]


def registration_options(opts: dict) -> dict:
    """The registration section's options that go to registration.register."""
    reg_opts = {k: v for k, v in opts.items() if k not in _NOT_MVS_OPTS}
    if "registration_binning" in reg_opts:
        reg_opts["registration_binning"] = {
            k: int(v) for k, v in reg_opts["registration_binning"].items()
        }
    return reg_opts


def _pairwise_kwargs(reg_opts: dict) -> dict:
    """The keyword arguments registration.register passes on to each pairwise
    registration (compute_pairwise_registrations), for 3D tiles with a channel
    axis, given the options register() is called with."""
    from multiview_stitcher import registration

    return dict(
        transform_key=METADATA_KEY,
        points_key=reg_opts.get("points_key", "beads"),
        prefilter_markers=reg_opts.get("prefilter_markers", False),
        registration_binning=reg_opts.get("registration_binning"),
        reg_res_level=reg_opts.get("reg_res_level"),
        overlap_tolerance=reg_opts.get("overlap_tolerance", 0.0),
        pairwise_reg_func=reg_opts.get(
            "pairwise_reg_func", registration.phase_correlation_registration
        ),
        pairwise_reg_func_kwargs=reg_opts.get("pairwise_reg_func_kwargs") or {},
    )


def _compute_pairs(msims_reg, edges, kwargs, n_parallel) -> list:
    """compute_pairwise_registrations' default path for the given edges:
    one result dict (transform, quality, bbox) per edge."""
    import dask
    from multiview_stitcher import registration

    xds = [
        registration.register_pair_of_msims_over_time(
            msims_reg[a], msims_reg[b], **kwargs
        )
        for a, b in edges
    ]
    n = max(1, int(n_parallel or len(xds) or 1))
    out = []
    with dask.config.set(scheduler="threads"):
        for i in range(0, len(xds), n):
            out += dask.compute(xds[i : i + n])[0]
    return out


class PairwisePrecompute:
    """Pairwise registrations computed before registration (while the tiles are
    imported, see steps.overlap), for MultiviewStitcherBackend.register.

    The candidate edges are those of the pruned adjacency graph over all tiles:
    registration.register builds that graph over the included tiles, and since
    the overlap test and the axis-aligned pruning look at one pair at a time,
    its edges are a subset. Each edge is registered as registration.register
    would (register_pair_of_msims_over_time with the same arguments), so the
    results are the same; edges not computed here are computed then."""

    def __init__(self, tiles, reg_channel: int, opts: dict):
        from multiview_stitcher import msi_utils, mv_graph

        self.reg_opts = registration_options(opts)
        self.kwargs = _pairwise_kwargs(self.reg_opts)
        self.n_parallel = int(opts.get("n_parallel_pairwise_regs", 64))
        msims = [
            msi_utils.get_msim_from_sim(_sim(tiles, i)) for i in range(tiles.n_tiles)
        ]
        name = list(tiles.channels)[int(reg_channel)]
        self.msims_reg = [
            msi_utils.multiscale_sel_coords(m, {"c": name}) for m in msims
        ]
        pairs = self.reg_opts.get("pairs")
        if pairs is None:
            pairs = candidate_pairs(
                msims, METADATA_KEY, self.reg_opts.get("overlap_tolerance")
            )
            pairs, _ = split_narrow_pairs(tiles, pairs, opts.get("min_overlap_px"))
        self.results: dict = {}  # (i, j) tile indices, i < j -> result
        self.seconds = 0.0
        self.edges: list = []
        if not pairs:
            return
        g = mv_graph.build_view_adjacency_graph_from_msims(
            self.msims_reg,
            transform_key=METADATA_KEY,
            pairs=pairs,
            overlap_tolerance=self.reg_opts.get("overlap_tolerance", 0.0),
        )
        g = mv_graph.prune_view_adjacency_graph(
            g,
            method="keep_axis_aligned",
            pruning_method_kwargs=self.reg_opts.get("pre_reg_pruning_method_kwargs")
            or {},
        )
        self.edges = sorted(tuple(sorted(e)) for e in g.edges)

    def ready(self, done) -> list:
        """Edges not computed yet whose two tiles are in done."""
        return [
            e
            for e in self.edges
            if e not in self.results and e[0] in done and e[1] in done
        ]

    def compute(self, edges) -> None:
        t0 = time.time()
        res = _compute_pairs(self.msims_reg, edges, self.kwargs, self.n_parallel)
        self.results.update(zip(edges, res))
        self.seconds += time.time() - t0

    def executor(self, sel: list, stats: dict):
        """pairwise_executor for registration.register over the tiles sel."""

        def run(msims_reg, edges, register_kwargs):
            if register_kwargs != self.kwargs:
                log.warning(
                    "pairwise registration arguments differ from the precomputed "
                    "ones; computing all %d pairs again",
                    len(edges),
                )
                stats.update(precomputed=0, computed=len(edges))
                return _compute_pairs(
                    msims_reg, edges, register_kwargs, self.n_parallel
                )
            keys = [tuple(sorted((sel[a], sel[b]))) for a, b in edges]
            todo = [k for k, e in zip(keys, edges) if k not in self.results]
            todo_edges = [e for k, e in zip(keys, edges) if k not in self.results]
            stats.update(precomputed=len(edges) - len(todo), computed=len(todo))
            if todo:
                log.info("%d pairs were not registered yet", len(todo))
                res = _compute_pairs(
                    msims_reg, todo_edges, register_kwargs, self.n_parallel
                )
                self.results.update(zip(todo, res))
            return [self.results[k] for k in keys]

        return run


class MultiviewStitcherBackend(StitchBackend):
    name = "multiview-stitcher"

    # ------------------------------------------------------------------
    def register(
        self, tiles, reg_channel, include, opts, pairwise=None
    ) -> RegistrationResult:
        """pairwise: a PairwisePrecompute for these tiles and reg_channel (its
        results are used; the remaining pairs are computed here)."""
        import dask
        from multiview_stitcher import msi_utils, registration

        msims = [
            msi_utils.get_msim_from_sim(_sim(tiles, i)) for i in range(tiles.n_tiles)
        ]
        sel = [i for i in range(tiles.n_tiles) if include[i]]
        reg_opts = registration_options(opts)
        pre_stats: dict = {}
        if pairwise is not None:
            reg_opts["pairwise_executor"] = pairwise.executor(sel, pre_stats)
        t0 = time.time()
        narrow: list = []
        if reg_opts.get("pairs") is None:
            pairs = candidate_pairs(
                [msims[i] for i in sel],
                METADATA_KEY,
                reg_opts.get("overlap_tolerance"),
            )
            log.info(
                "%d candidate pairs (bounding boxes intersect) in %.1fs",
                len(pairs),
                time.time() - t0,
            )
            by_tile = {(sel[a], sel[b]): (a, b) for a, b in pairs}
            keep, dropped = split_narrow_pairs(
                tiles, by_tile, opts.get("min_overlap_px")
            )
            reg_opts["pairs"] = [by_tile[k] for k in keep]
            narrow = [
                {"a": a, "b": b, "overlap_px": dropped[(a, b)]}
                for a, b in face_pairs(tiles, sorted(dropped))
            ]
            if narrow:
                log.warning(
                    "%d tile pairs overlap by less than %g px (as little as %g px) and "
                    "are not registered; those tiles stay at their stage positions "
                    "relative to each other",
                    len(narrow),
                    float(opts["min_overlap_px"]),
                    min(p["overlap_px"] for p in narrow),
                )
            if narrow and not reg_opts["pairs"]:
                return RegistrationResult(
                    affines=np.stack([np.eye(4)] * tiles.n_tiles),
                    info={
                        "seconds": round(time.time() - t0, 1),
                        "n_registered": 0,
                        "pairs": [],
                        "narrow_pairs": narrow,
                    },
                )
        # record every pairwise result before the quality filter drops some
        # (multiview-stitcher only returns the kept edges)
        from multiview_stitcher import mv_graph

        seen = {}
        filter_edges = mv_graph.filter_edges

        def _recording_filter(g, *a, **kw):
            seen["graph"] = g.copy()
            return filter_edges(g, *a, **kw)

        mv_graph.filter_edges = _recording_filter
        try:
            with dask.config.set(scheduler="threads"):
                out = registration.register(
                    [msims[i] for i in sel],
                    reg_channel_index=int(reg_channel),
                    transform_key=METADATA_KEY,
                    new_transform_key=REGISTERED_KEY,
                    pre_registration_pruning_method="keep_axis_aligned",
                    post_registration_do_quality_filter=True,
                    post_registration_quality_threshold=float(
                        opts.get("quality_threshold", 0.6)
                    ),
                    n_parallel_pairwise_regs=int(
                        opts.get("n_parallel_pairwise_regs", 64)
                    ),
                    return_dict=True,
                    **reg_opts,
                )
        finally:
            mv_graph.filter_edges = filter_edges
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
        info = {"seconds": round(time.time() - t0, 1), "n_registered": len(sel)}
        if narrow:
            info["narrow_pairs"] = narrow
        if pairwise is not None:
            info["pairwise_precomputed"] = dict(
                pre_stats, seconds_before=round(pairwise.seconds, 1)
            )
        try:
            info["pairs"] = pair_metrics(out, seen.get("graph"), sel)
        except Exception as e:  # noqa: BLE001 (metrics are QC only)
            log.warning("could not read registration metrics: %s", e)
        return RegistrationResult(affines=affines, info=info)

    # ------------------------------------------------------------------
    def fuse_box(self, tiles, affines, origin, spacing, shape, registered=True):
        """One box of the output (world origin, spacing, shape; zyx) fused on
        the CPU, as (c, z, y, x) float32. registered=False: tiles at their stage
        positions. Only tiles overlapping the box are read."""
        import dask
        from multiview_stitcher import fusion

        _fusion_pool.disable_cupy_clear()
        key = (id(tiles), id(affines))
        if getattr(self, "_box_sims", (None,))[0] != key:
            self._box_sims = (key, build_sims(tiles, affines))
        sims = self._box_sims[1]
        dims = ("z", "y", "x")
        osp = {
            "spacing": {d: float(v) for d, v in zip(dims, spacing)},
            "origin": {d: float(v) for d, v in zip(dims, origin)},
            "shape": {d: int(v) for d, v in zip(dims, shape)},
        }
        out = fusion.fuse(
            sims,
            transform_key=REGISTERED_KEY if registered else METADATA_KEY,
            output_stack_properties=osp,
            output_chunksize={d: int(v) for d, v in zip(dims, shape)},
            backend="numpy",
        )
        with dask.config.set(scheduler="threads"):
            arr = np.asarray(out.data.compute(), np.float32)
        return arr.reshape((-1,) + tuple(int(v) for v in shape))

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
            # loses from the extra memory (whole-brain slab benchmark, #80).
            # 2 GB holds the sweep front of a task box (auto task_groups): each
            # input chunk is decoded ~1.14x, 1.49x with 1 GB (#116)
            cache_mb = 2048 if backend == "cupy" else 0
        cache_mb = float(cache_mb)
        block_run = opts.get("block_run", "auto")
        if block_run in (None, "auto"):
            block_run = 4 if cache_mb > 0 else 1
        block_run = max(1, int(block_run))
        # pyramid level 1 written by the fusion workers from the blocks they
        # fuse (no read-back of level 0); "mvs": multiview-stitcher's pyramid
        level1 = str(opts.get("pyramid_level1", "workers"))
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
        method = resolve_method(tiles, affines, osp, opts)
        if opts.get("x_weights") and method != "translation":
            raise ValueError("x_weights needs translation fusion")
        # translation fusion with cupy: flatfield + gains applied on the GPU to
        # raw chunks (identical values, no CPU float passes; issue #97)
        device_correction = bool(opts.get("device_correction", True))
        cache_unit = str(opts.get("cache_unit", "chunk"))
        # level-1 groups (2x2x2 output blocks) per worker task (z, y, x), fused
        # in order along task_sweep (issue #116)
        task_sweep = str(opts.get("task_sweep", "auto"))
        if task_sweep == "auto":
            # the in-plane axis across which tiles are narrower: the sweep then
            # keeps few tiles in its front
            ty, tx = (int(n) for n in tiles.data.shape[-2:])
            task_sweep = "x" if tx <= ty else "y"
        task_groups = opts.get("task_groups", "auto")
        if task_groups in (None, "auto"):
            # boxes only help with the cache
            task_groups = "auto" if cache_mb > 0 else (1, 1, 1)
        else:
            task_groups = tuple(int(v) for v in task_groups)

        state = {
            "executor": None,
            "func": None,
            "batches": [],
            "pool_s": 0.0,
            "capture": False,
            # progress events: finished level-0 output blocks
            "blocks_done": 0,
            "blocks_total": _n_output_blocks(sims, osp, output_chunksize),
        }
        bboxes = _fusion_pool.tile_bboxes(
            tiles.origins,
            tiles.spacing,
            [tiles.data.shape[-3:]] * tiles.n_tiles,
            np.eye(4)[None].repeat(tiles.n_tiles, 0) if affines is None else affines,
        )

        def start_pool(func):
            tp = time.time()
            wfunc = func
            if tile_filter and method == "multiview-stitcher":
                wfunc = _fusion_pool.TileFilteredFuseChunk(func, bboxes)
                kw = func.keywords
                grid = [kw["ns_shape"][d] for d in kw["nsdims"]] + [
                    -(-n // c) for n, c in zip(wfunc.shape, wfunc.chunk)
                ]
                n_sel = [len(wfunc.tiles_for_block(b)) for b in np.ndindex(*grid)]
                state["tiles_per_block"] = round(float(np.mean(n_sel)), 2)
                state["empty_blocks"] = int(np.sum(np.asarray(n_sel) == 0))
            if n_workers <= 1:
                _fusion_pool.init(wfunc, backend, diag, cache_mb, state["capture"])
                state["executor"] = ThreadPoolExecutor(1)
            elif dispatch == "initializer":
                state["executor"] = parallel.pool(
                    n_workers,
                    initializer=_fusion_pool.init,
                    initargs=(wfunc, backend, diag, cache_mb, state["capture"]),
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
            level = 0 if func is state["func"] else 1
            if dispatch == "per_task" or func is not state["func"]:
                # pyramid levels (or per-task dispatch): pickle func per task
                results = state["executor"].map(func, block_ids)
            else:
                results = state["executor"].map(
                    _fusion_pool.run, block_ids, chunksize=block_run
                )
            for _ in results:
                if level == 0:
                    _block_done(state)
            state["batches"].append((len(block_ids), time.time() - tb, level))

        t0 = time.time()
        ngff = str(opts.get("ngff_version", "0.4"))
        batch_options = {"batch_func": batch_func, "n_batch": max(1, n_workers) * 8}
        zkw = output_zarr_kwargs(ngff, opts.get("output_compressor"))
        grouped = (
            level1 == "workers"
            and dispatch == "initializer"
            and _level1_factors(osp) is not None
        )
        try:
            if method == "translation":
                state["capture"] = True
                _fuse_with_level1(
                    sims,
                    osp,
                    output_chunksize,
                    backend,
                    str(out_path),
                    ngff,
                    state,
                    start_pool,
                    batch_options,
                    zkw,
                    make_func=lambda info: translation_fuser(
                        tiles,
                        affines,
                        info,
                        str(out_path),
                        backend,
                        device_correction=device_correction,
                        cache_unit=cache_unit,
                        x_weights=opts.get("x_weights"),
                    ),
                    level1=grouped,
                    task_groups=task_groups,
                    task_sweep=task_sweep,
                    n_workers=n_workers,
                )
            elif grouped:
                state["capture"] = True
                _fuse_with_level1(
                    sims,
                    osp,
                    output_chunksize,
                    backend,
                    str(out_path),
                    ngff,
                    state,
                    start_pool,
                    batch_options,
                    zkw,
                    task_groups=task_groups,
                    task_sweep=task_sweep,
                    n_workers=n_workers,
                )
            else:
                fusion.fuse(
                    sims,
                    transform_key=REGISTERED_KEY,
                    output_stack_properties=osp,
                    output_chunksize=output_chunksize,
                    backend=backend,
                    output_zarr_url=str(out_path),
                    zarr_options={
                        "ome_zarr": True,
                        "ngff_version": ngff,
                        "zarr_array_creation_kwargs": dict(zkw),
                    },
                    batch_options=batch_options,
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
                    "chunk_cache_dropped": int(sum(w.get("dropped", 0) for w in ws)),
                    "chunk_cache_peak_mb": round(
                        max(w.get("peak_bytes", 0) for w in ws) / 2**20, 1
                    ),
                    "translation_tile_blocks": int(
                        sum(w.get("tile_blocks", 0) for w in ws)
                    ),
                }
        finally:
            if state["executor"] is not None:
                state["executor"].shutdown()
        elapsed = time.time() - t0
        shape = [int(osp["shape"][d]) for d in ("z", "y", "x")]
        n_vox = len(tiles.channels) * math.prod(shape)
        stats = {
            "method": method,
            "device_correction": bool(
                device_correction and method == "translation" and backend == "cupy"
            ),
            "backend": backend,
            "n_workers": n_workers,
            "dispatch": dispatch,
            "diagonal_resampling": diag,
            "tile_filter": tile_filter,
            "chunk_cache_mb": cache_mb,
            "block_run": block_run,
            "cache_unit": cache_unit,
            "task_groups": state.get("task_groups") if grouped else None,
            "task_sweep": task_sweep if grouped else None,
            "n_tasks": state.get("n_tasks"),
            "pyramid_level1": "workers" if grouped else "mvs",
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


def resolve_method(tiles: TileSet, affines, osp, opts) -> str:
    """fusion.method: "translation" (TranslationFuser) or "multiview-stitcher".
    auto: translation when every affine is a translation (within
    fusion.translation_tolerance_vox across a tile) and the output has the
    tile spacing."""
    from . import translation

    method = str(opts.get("method", "auto"))
    if method in ("mvs", "multiview-stitcher"):
        return "multiview-stitcher"
    if method not in ("auto", "translation"):
        raise ValueError(
            f"fusion.method must be auto, translation or multiview-stitcher, "
            f"not {method!r}"
        )
    ok, why = translation.eligibility(
        affines,
        tiles.data.shape[-3:],
        tiles.spacing,
        [osp["spacing"][d] for d in ("z", "y", "x")],
        float(opts.get("translation_tolerance_vox", 0.01)),
    )
    if not ok and method == "translation":
        raise ValueError(f"fusion.method translation: {why}")
    log.info(
        "fusion method: %s (%s)", "translation" if ok else "multiview-stitcher", why
    )
    return "translation" if ok else "multiview-stitcher"


def translation_fuser(
    tiles,
    affines,
    info,
    out_path,
    backend,
    device_correction=True,
    cache_unit="chunk",
    x_weights=None,
):
    """TranslationFuser for the level-0 array prepared by multiview-stitcher's
    prepare_block_fusion (same shape, chunks and block ids)."""
    import os

    from .translation import TranslationFuser

    osp = info["output_stack_properties"]
    kw = info["func"].keywords
    dims = ("z", "y", "x")
    return TranslationFuser(
        tiles,
        affines,
        os.path.join(out_path, "0"),
        [osp["origin"][d] for d in dims],
        [osp["shape"][d] for d in dims],
        [kw["output_chunksize"][d] for d in dims],
        list(kw["nsdims"]),
        backend=backend,
        device_correction=device_correction,
        cache_unit=cache_unit,
        x_weights=x_weights,
    )


def output_zarr_kwargs(ngff: str, compressor=None) -> dict:
    """zarr array creation kwargs for the fused OME-Zarr levels: the NGFF
    version's (zarr v2 for 0.4) plus an optional compressor, a numcodecs
    config such as {"id": "zstd", "level": 1} or {"id": "blosc", "cname":
    "lz4", "clevel": 5, "shuffle": 1} (None: zarr's default, zstd)."""
    from multiview_stitcher import ngff_utils

    zkw = ngff_utils.update_zarr_array_creation_kwargs_for_ngff_version(ngff, None)
    if compressor:
        import numcodecs

        if str(ngff) != "0.4":
            raise ValueError("ome_zarr.compressor is only supported for NGFF 0.4")
        zkw["compressor"] = numcodecs.get_codec(dict(compressor))
    return zkw


def _n_output_blocks(sims, osp, output_chunksize) -> int:
    """Level-0 output blocks (non-spatial dims x spatial chunk grid)."""
    ns = [int(n) for d, n in sims[0].sizes.items() if d not in ("z", "y", "x")]
    grid = [-(-int(osp["shape"][d]) // int(output_chunksize[d])) for d in "zyx"]
    return int(np.prod(ns + grid))


def _block_done(state, n: int = 1) -> None:
    state["blocks_done"] += n
    events.progress(state["blocks_done"], state["blocks_total"], "blocks")


def _level1_factors(osp):
    """multiview-stitcher's level-1 downscale factors (z, y, x) if each is 1 or
    2 (then a level-1 chunk is made of whole level-0 blocks), else None."""
    from multiview_stitcher import msi_utils

    shape = {d: int(osp["shape"][d]) for d in ("z", "y", "x")}
    _, rel, _ = msi_utils.calc_resolution_levels(shape)
    if len(rel) < 2:
        return None
    f = tuple(int(rel[1][d]) for d in ("z", "y", "x"))
    return f if all(x in (1, 2) for x in f) and max(f) == 2 else None


def task_boxes(grid, box, sweep="y"):
    """Split a (z, y, x) grid into boxes of box (clipped at the edges), in
    z, y, x order of their corners; each box lists its cells with the sweep
    axis ("z", "y" or "x") outermost, then the other axes in z, y, x order.
    A worker fusing the cells of a box in this order reuses the tile chunks
    shared by neighbouring cells along the sweep while they are cached (the
    cross-section of the box is the cache's working set)."""
    ax = "zyx".index(sweep)
    order = [ax] + [a for a in range(3) if a != ax]
    box = [max(1, int(b)) for b in box]
    out = []
    for corner in itertools.product(*[range(0, n, b) for n, b in zip(grid, box)]):
        rng = [range(c, min(c + b, n)) for c, b, n in zip(corner, box, grid)]
        cells = []
        for t in itertools.product(*[rng[a] for a in order]):
            k = [0, 0, 0]
            for a, v in zip(order, t):
                k[a] = v
            cells.append(tuple(k))
        out.append(cells)
    return out


def auto_task_groups(grid, sweep, n_workers, n_other=1, per_worker=3):
    """Level-1 groups per fusion task (z, y, x) for a (z, y, x) grid of groups
    (n_other: channels etc., one task set each): one z group, 7 groups along
    the sweep axis and 4 across it, halved (the larger first) until there are
    at least per_worker tasks per worker. With a 2 GB cache this decodes each
    input chunk ~1.15x on the reference whole brain (issue #116)."""
    ax = "zyx".index(sweep)
    box = [1, 4, 4]
    box[ax] = 7
    box = [min(b, n) for b, n in zip(box, grid)]

    def n_tasks(b):
        return n_other * int(np.prod([-(-n // k) for n, k in zip(grid, b)]))

    while n_tasks(box) < per_worker * max(1, n_workers) and max(box) > 1:
        k = int(np.argmax(box))
        box[k] = -(-box[k] // 2)
    return tuple(box)


def _fuse_with_level1(
    sims,
    osp,
    output_chunksize,
    backend,
    out_path,
    ngff,
    state,
    start_pool,
    batch_options,
    zkw,
    make_func=None,
    level1=True,
    task_groups=(1, 1, 1),
    task_sweep="y",
    n_workers=1,
):
    """Level 0 like multiview-stitcher's fuse(output_zarr_url=...), but each
    task fuses the 2x2x2 level-0 blocks of one level-1 chunk and writes that
    chunk (_fusion_pool.run_group); the rest of the pyramid and the metadata
    are then written by multiview-stitcher, which keeps the existing levels.

    make_func(info) -> block function replacing multiview-stitcher's (info:
    prepare_block_fusion's result), e.g. the translation-only fuser.
    level1=False: level 0 only (one task per block); multiview-stitcher builds
    every other level.
    task_groups (z, y, x): level-1 groups per task, fused in order along
    task_sweep (see task_boxes), or "auto" (auto_task_groups for n_workers)."""
    import itertools
    import os
    import shutil

    import dask.array as da
    import zarr
    from multiview_stitcher import ngff_utils
    from multiview_stitcher import spatial_image_utils as si_utils
    from multiview_stitcher.fusion import _core

    if os.path.exists(out_path):
        shutil.rmtree(out_path)
    store0 = os.path.join(out_path, "0")
    # the per-chunk arguments multiview-stitcher's fuse() passes (its defaults)
    fuse_kwargs = {
        "images": sims,
        "transform_key": REGISTERED_KEY,
        "fusion_func": _core.weighted_average_fusion,
        "fusion_func_kwargs": None,
        "weights_func": None,
        "weights_func_kwargs": None,
        "output_spacing": None,
        "output_stack_mode": "union",
        "output_origin": None,
        "output_shape": None,
        "output_stack_properties": osp,
        "output_chunksize": output_chunksize,
        "overlap_in_pixels": None,
        "trim_overlap": True,
        "interpolation_order": 1,
        "blending_widths": None,
        "backend": backend,
    }
    info = _core.prepare_block_fusion(
        store0,
        fuse_kwargs=fuse_kwargs,
        zarr_array_creation_kwargs=dict(zkw),
        verbose=False,
    )
    func, nblocks = info["func"], [int(n) for n in info["nblocks"]]
    osp = info["output_stack_properties"]
    if make_func is not None:
        func = make_func(info)
    state["blocks_total"] = int(np.prod(nblocks))
    events.progress(0, state["blocks_total"], "blocks")
    start_pool(func)
    if not level1:
        block_ids = list(np.ndindex(*nblocks))
        tb = time.time()
        for _ in state["executor"].map(_fusion_pool.run, block_ids, chunksize=4):
            _block_done(state)
        state["batches"].append((len(block_ids), time.time() - tb, 0))
        log.info("level 0: %d blocks in %.1fs", len(block_ids), time.time() - tb)

    if level1:
        l0 = zarr.open_array(store0, mode="r")
        shape0 = tuple(l0.shape)
        # multiview-stitcher's pyramid levels use the level-0 dask chunks, i.e.
        # the zarr chunks clipped to the array shape
        chunks0 = tuple(min(c, n) for c, n in zip(l0.chunks, shape0))
        n_ns = len(shape0) - 3
        factors = _level1_factors(osp)
        shape1 = shape0[:n_ns] + tuple(s // f for s, f in zip(shape0[n_ns:], factors))
        store1 = os.path.join(out_path, "1")
        zarr.open(
            store1,
            shape=shape1,
            chunks=chunks0,
            dtype=l0.dtype,
            config={"write_empty_chunks": True},
            fill_value=0,
            mode="w",
            **dict(zkw),
        )
        groups = {}
        for ns in np.ndindex(*nblocks[:n_ns]):
            # groups cover every level-0 block (a last block of 1 voxel only
            # contributes to level 0)
            for k in np.ndindex(*[-(-n // f) for n, f in zip(nblocks[n_ns:], factors)]):
                members = [
                    ns + tuple(f * ki + di for ki, di, f in zip(k, d, factors))
                    for d in itertools.product(*[range(f) for f in factors])
                    if all(
                        f * ki + di < n
                        for ki, di, f, n in zip(k, d, factors, nblocks[n_ns:])
                    )
                ]
                region1 = tuple(slice(i, i + 1) for i in ns) + tuple(
                    slice(min(ki * c, s1), min((ki + 1) * c, s1))
                    for ki, c, s1 in zip(k, chunks0[n_ns:], shape1[n_ns:])
                )
                groups[ns + k] = (members, store1, region1, shape0, factors)
        # one task per box of level-1 groups, fused in sweep order by one
        # worker, so its chunk cache serves the tile chunks the groups share
        ggrid = [-(-n // f) for n, f in zip(nblocks[n_ns:], factors)]
        n_ns_total = int(np.prod(nblocks[:n_ns]))
        if task_groups == "auto":
            task_groups = auto_task_groups(ggrid, task_sweep, n_workers, n_ns_total)
        state["task_groups"] = [int(v) for v in task_groups]
        tasks = [
            [groups[ns + k] for k in box]
            for ns in np.ndindex(*nblocks[:n_ns])
            for box in task_boxes(ggrid, task_groups, task_sweep)
        ]
        state["n_tasks"] = len(tasks)
        tb = time.time()
        n_done = 0
        for n in state["executor"].map(_fusion_pool.run_groups, tasks):
            n_done += n
            _block_done(state, n)
        state["batches"].append((n_done, time.time() - tb, 0))
        log.info("level 0 and 1: %d blocks in %.1fs", n_done, time.time() - tb)

    fused = si_utils.get_sim_from_array(
        array=da.from_zarr(store0),
        dims=list(sims[0].dims),
        transform_key=REGISTERED_KEY,
        scale=osp["spacing"],
        translation=osp["origin"],
        c_coords=sims[0].coords["c"].values,
        t_coords=sims[0].coords["t"].values,
    )
    ngff_utils.copy_ngff_time_transform(sims[0], fused)
    ngff_utils.write_sim_to_ome_zarr(
        fused,
        output_zarr_url=out_path,
        overwrite=False,
        batch_options=batch_options,
        zarr_array_creation_kwargs=dict(zkw),
        ngff_version=ngff,
    )


register_backend(MultiviewStitcherBackend.name, MultiviewStitcherBackend)
