"""Worker-side helpers for chunked fusion with a process pool.

multiview-stitcher's fuse() calls batch_func(fuse_chunk, block_ids) with the same
fuse_chunk for every batch. fuse_chunk carries all tile images (dask graphs):
~18 MB pickled for 76 tiles, ~0.8 s to pickle and ~1.2 s to unpickle. With
executor.map(fuse_chunk, block_ids) that happens for every block, serially in
the main process, which limited whole-brain fusion to ~24 Mvox/s on both CPU
and GPU. Instead, give fuse_chunk to each worker once (pool initializer: copied
by fork, or pickled once per worker with spawn) and send only block ids.
"""

_FUNC = None


def init(func):
    global _FUNC
    _FUNC = func


def run(block_id):
    return _FUNC(block_id)


def noop(x):
    return x
