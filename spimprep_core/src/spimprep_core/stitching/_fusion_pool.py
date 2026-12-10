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


def init(func, backend="numpy", diagonal_resampling=False):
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
    _FUNC = func


def run(block_id):
    return _FUNC(block_id)


def noop(x):
    return x
