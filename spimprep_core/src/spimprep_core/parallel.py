"""Process pools that work on Linux, macOS and Windows.

zarr-python 3 serialises chunk encoding and I/O through one event loop per
process, so threads do not scale for zarr reads/writes; all heavy steps use
process pools instead. On Linux the pool forks (workers inherit the parent's
state). macOS and Windows use spawn, so worker functions must be importable
module-level functions and per-worker state is passed once through the pool
initializer (pickled once and sent to each worker), never through globals of
the caller.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing.reduction import ForkingPickler
from typing import Any, Callable, Iterable

from . import events

log = logging.getLogger("spimprep")

_START_METHOD = "auto"


def set_start_method(method: str | None) -> None:
    global _START_METHOD
    _START_METHOD = method or "auto"


def start_method() -> str:
    if _START_METHOD and _START_METHOD != "auto":
        return _START_METHOD
    return "fork" if sys.platform.startswith("linux") else "spawn"


def mp_context(method: str | None = None):
    return mp.get_context(method or start_method())


# thread pools of numerical libraries; one thread per worker in pools of
# several workers (the parallelism comes from the pool)
_THREAD_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)


def _spawned_worker_init(env: dict, payload: bytes) -> None:
    """Initializer of spawned/forkserver workers: limit library threads, then
    unpickle and run the real initializer.

    The env vars must be set before numpy (OpenBLAS) is imported, which
    happens when the initializer's arguments are unpickled, so those arrive
    as bytes. Otherwise every worker starts BLAS thread pools sized to the
    whole machine (fork children don't, they inherit the parent's libraries).
    """
    for k, v in env.items():
        os.environ.setdefault(k, v)
    initializer, initargs = pickle.loads(payload)
    if initializer is not None:
        initializer(*initargs)


# Windows: ProcessPoolExecutor waits on its workers with WaitForMultipleObjects
# (at most 64 handles), so Python refuses more than 61 workers there
# ("max_workers must be <= 61"), even on machines with more CPUs.
WINDOWS_MAX_WORKERS = 61
_capped_logged = False


def cap_workers(n_workers: int, platform: str = sys.platform) -> int:
    """n_workers, capped at the most processes a pool may have on this platform."""
    global _capped_logged
    n = max(1, int(n_workers))
    if platform == "win32" and n > WINDOWS_MAX_WORKERS:
        if not _capped_logged:
            log.info(
                "using %d worker processes instead of %d (the most Python allows on "
                "Windows)",
                WINDOWS_MAX_WORKERS,
                n,
            )
            _capped_logged = True
        return WINDOWS_MAX_WORKERS
    return n


def pool(
    n_workers: int,
    initializer=None,
    initargs=(),
    start_method: str | None = None,
    worker_threads: int | None = 1,
) -> ProcessPoolExecutor:
    """Process pool.

    start_method overrides the global one (e.g. "spawn" for work that must not
    share state with this process, such as CUDA). With spawn/forkserver and
    several workers, numerical libraries in each worker are limited to
    worker_threads threads (None: no limit) unless the variables are set; the
    initializer and its arguments are pickled once, not once per worker.
    """
    n_workers = cap_workers(n_workers)
    ctx = mp_context(start_method)
    if ctx.get_start_method() != "fork":
        limit = worker_threads if n_workers > 1 else None
        env = {k: str(limit) for k in _THREAD_VARS} if limit else {}
        # same pickler multiprocessing itself uses for initargs
        payload = bytes(ForkingPickler.dumps((initializer, tuple(initargs))))
        initializer, initargs = _spawned_worker_init, (env, payload)
    return ProcessPoolExecutor(
        n_workers, mp_context=ctx, initializer=initializer, initargs=tuple(initargs)
    )


def run_tasks(
    func: Callable,
    tasks: list,
    n_workers: int,
    initializer: Callable | None = None,
    initargs: Iterable[Any] = (),
    label: str = "tasks",
    ordered: bool = True,
    n_reports: int = 20,
    unit: str | None = None,
    stage: str | None = None,
) -> list:
    """Run func(*task) (or func(task) for non-tuple tasks) over tasks in a process
    pool; returns results (in task order if ordered). With n_workers <= 1 runs
    in-process (handy for debugging).

    unit: also write progress events (spimprep_core.events) counting finished
    tasks in this unit, for the current step and the given stage."""
    tasks = list(tasks)

    def report(done):
        if unit is not None:
            events.progress(done, len(tasks), unit, stage=stage)

    report(0)
    t0 = time.time()
    results: list = [None] * len(tasks)
    step = max(1, len(tasks) // max(1, n_reports))

    def call_args(t):
        return t if isinstance(t, tuple) else (t,)

    if n_workers <= 1 or len(tasks) <= 1:
        if initializer is not None:
            initializer(*initargs)
        for i, t in enumerate(tasks):
            results[i] = func(*call_args(t))
            report(i + 1)
            if (i + 1) % step == 0:
                log.info(
                    "%s: %d/%d (%.0fs)", label, i + 1, len(tasks), time.time() - t0
                )
        return results

    with pool(min(n_workers, len(tasks)), initializer, tuple(initargs)) as ex:
        futs = {ex.submit(func, *call_args(t)): i for i, t in enumerate(tasks)}
        for k, f in enumerate(as_completed(futs)):
            results[futs[f]] = f.result()
            report(k + 1)
            if (k + 1) % step == 0 or k + 1 == len(tasks):
                log.info(
                    "%s: %d/%d (%.0fs)", label, k + 1, len(tasks), time.time() - t0
                )
    return results
