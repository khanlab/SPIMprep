"""Worker-side state for chunked fusion (importable, so it works with spawn)."""

_FUNC = None


def disable_cupy_clear():
    """multiview-stitcher (0.1.64) calls clear_cupy_memory() after every block
    whenever cupy is importable, even with backend='numpy'; without a GPU that
    raises. Only collect garbage instead."""
    import gc

    from multiview_stitcher import misc_utils
    from multiview_stitcher import weights as mvs_weights

    def _clear_memory_cpu():
        gc.collect()
        return False

    misc_utils.clear_cupy_memory = _clear_memory_cpu
    mvs_weights.clear_cupy_memory = _clear_memory_cpu


def quiet_warnings():
    """multiview-stitcher's pyramid writes trigger a dask PerformanceWarning per
    block (rechunking to the zarr chunk grid); harmless, but floods the log."""
    import warnings

    warnings.filterwarnings("ignore", message=".*will be rechunked along axis.*")


def _diagonal_to_1d(matrix):
    """(n, n) matrix with zero off-diagonal -> its diagonal (numpy), else None."""
    try:
        import numpy as np

        m = matrix.get() if hasattr(matrix, "get") else np.asarray(matrix)
    except Exception:  # noqa: BLE001
        return None
    if m.ndim != 2 or m.shape[0] != m.shape[1]:
        return None
    d = np.diagonal(m).copy()
    if np.any(m - np.diag(d)):
        return None
    return d


def use_diagonal_resampling():
    """Resample with scipy/cupyx affine_transform's 1-D (diagonal) matrix path
    when the matrix has no off-diagonal terms (translation and scaling only,
    e.g. translation registration and the blending weights). The full-matrix
    path goes through the general geometric transform and is ~1.5x slower on
    the CPU; results are identical. multiview-stitcher (0.1.64) always passes
    the full matrix."""
    import warnings

    from multiview_stitcher import transformation

    if getattr(transformation, "_spimprep_diagonal", False):
        return

    def wrap(func, to_backend):
        def affine_transform(input, matrix, *args, **kwargs):
            d = _diagonal_to_1d(matrix)
            if d is not None:
                matrix = to_backend(d)
            with warnings.catch_warnings():
                # "The behavior of affine_transform with a 1-D array supplied
                # for the matrix parameter has changed in SciPy 0.18.0"
                warnings.simplefilter("ignore", UserWarning)
                return func(input, matrix, *args, **kwargs)

        return affine_transform

    transformation.affine_transform = wrap(transformation.affine_transform, lambda d: d)
    if transformation.cp is not None:
        import cupyx.scipy.ndimage as cnd

        transformation.cupyx = _CupyxProxy(
            wrap(cnd.affine_transform, transformation.cp.asarray)
        )
    transformation._spimprep_diagonal = True


class _CupyxProxy:
    """Stands in for the ``cupyx`` module inside multiview_stitcher.transformation
    (which calls cupyx.scipy.ndimage.affine_transform) without patching cupyx
    itself."""

    def __init__(self, affine_transform):
        import types

        import cupyx

        nd = types.SimpleNamespace(affine_transform=affine_transform)
        self.scipy = types.SimpleNamespace(ndimage=nd)
        self._cupyx = cupyx

    def __getattr__(self, name):
        return getattr(self._cupyx, name)


def init(func, backend="numpy", diagonal_resampling=False, chunk_cache_mb=0):
    global _FUNC
    import dask

    quiet_warnings()

    # each block's graph is small: keep it single-threaded inside the worker,
    # parallelism comes from the pool
    dask.config.set(scheduler="single-threaded")
    if backend != "cupy":
        disable_cupy_clear()
    if diagonal_resampling:
        use_diagonal_resampling()
    from .base import set_chunk_cache

    set_chunk_cache(chunk_cache_mb)
    _FUNC = func
    # the tiles' xarray/dask objects live for the whole pool; multiview-stitcher
    # calls gc.collect() after every block (cupy), which would walk them each time
    import gc

    gc.collect()
    gc.freeze()


def run(block_id):
    return _FUNC(block_id)


def noop(x):
    return x


def worker_stats(_=None):
    """What this worker ran: chunk cache hits/misses and tile-filtered blocks."""
    import os

    from .base import chunk_cache_stats

    st = chunk_cache_stats()
    st["pid"] = os.getpid()
    st["filtered_blocks"] = len(getattr(_FUNC, "n_selected", []))
    return st


class TileFilteredFuseChunk:
    """Wraps multiview-stitcher's fuse_chunk (a partial of _fuse_chunk_to_zarr)
    so each output block is fused from only the tiles whose (registered)
    bounding box overlaps it.

    multiview-stitcher plans every block over all views: selecting the block's
    channel on every view and checking every view's alignment costs O(n_tiles)
    Python work per block (~3.5 s of ~7 s per 256^3 block with 188 tiles on the
    GPU). Views that do not overlap a block contribute zero weight, so leaving
    them out gives the same voxels.

    tile_bboxes: (n_tiles, 2, 3) world min/max (zyx, um) of each tile's voxel
    centres after its registration affine. margin_vox: extra output voxels
    around each block (interpolation support).
    """

    def __init__(self, func, tile_bboxes, margin_vox=2.0):
        self.func = func
        self.tile_bboxes = tile_bboxes
        self.margin_vox = float(margin_vox)
        kw = func.keywords
        osp = kw["output_stack_properties"]
        self.sdims = list(osp["shape"].keys())
        self.n_ns = len(kw["nsdims"])
        self.spacing = [float(osp["spacing"][d]) for d in self.sdims]
        self.origin = [float(osp["origin"][d]) for d in self.sdims]
        self.shape = [int(osp["shape"][d]) for d in self.sdims]
        self.chunk = [int(kw["output_chunksize"][d]) for d in self.sdims]
        fk = kw["fuse_kwargs"]
        key = "images" if fk.get("images") is not None else "sims"
        self.images_key = key
        self.images = fk.get(key)
        if self.images is None or fk.get("_serialized_zarr_sims") is not None:
            raise ValueError("TileFilteredFuseChunk needs fuse_kwargs['images']")
        self.n_selected = []

    def tiles_for_block(self, block_id):
        import numpy as np

        sp = block_id[self.n_ns :]
        lo, hi = [], []
        for i, b in enumerate(sp):
            start = b * self.chunk[i]
            stop = min(self.shape[i], start + self.chunk[i]) - 1
            m = self.margin_vox * self.spacing[i]
            lo.append(self.origin[i] + start * self.spacing[i] - m)
            hi.append(self.origin[i] + stop * self.spacing[i] + m)
        lo, hi = np.asarray(lo), np.asarray(hi)
        bb = self.tile_bboxes
        hit = np.all((bb[:, 1] >= lo) & (bb[:, 0] <= hi), axis=1)
        return np.flatnonzero(hit)

    def __call__(self, block_id):
        import functools

        sel = self.tiles_for_block(block_id)
        self.n_selected.append(len(sel))
        if len(sel) == 0:
            # nothing to fuse: the chunk stays unwritten (reads as fill value 0)
            return None
        kw = dict(self.func.keywords)
        fk = dict(kw["fuse_kwargs"])
        fk[self.images_key] = [self.images[i] for i in sel]
        kw["fuse_kwargs"] = fk
        return functools.partial(self.func.func, *self.func.args, **kw)(block_id)


def tile_bboxes(origins, spacing, shapes, affines):
    """(n, 2, 3) world min/max of the voxel centres of each tile (zyx) after
    its (4, 4) affine: x_world = A @ (origin + spacing * p)."""
    import itertools

    import numpy as np

    out = []
    for o, shp, A in zip(origins, shapes, affines):
        corners = np.array(
            [
                np.asarray(o)
                + np.asarray(spacing) * np.array(c) * (np.asarray(shp) - 1)
                for c in itertools.product((0, 1), repeat=3)
            ]
        )
        w = corners @ np.asarray(A)[:3, :3].T + np.asarray(A)[:3, 3]
        out.append([w.min(0), w.max(0)])
    return np.asarray(out, float)
