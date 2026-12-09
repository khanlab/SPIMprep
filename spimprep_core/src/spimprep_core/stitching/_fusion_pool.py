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


def init(func, backend="numpy"):
    global _FUNC
    import dask

    # each block's graph is small: keep it single-threaded inside the worker,
    # parallelism comes from the pool
    dask.config.set(scheduler="single-threaded")
    if backend != "cupy":
        disable_cupy_clear()
    _FUNC = func


def run(block_id):
    return _FUNC(block_id)


def noop(x):
    return x
