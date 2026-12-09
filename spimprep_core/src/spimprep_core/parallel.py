"""Process pools that work on Linux, macOS and Windows.

zarr-python 3 serialises chunk encoding and I/O through one event loop per
process, so threads do not scale for zarr reads/writes; all heavy steps use
process pools instead. On Linux the pool forks (workers inherit the parent's
state). macOS and Windows use spawn, so worker functions must be importable
module-level functions and per-worker state is passed once through the pool
initializer (pickled once per worker), never through globals of the caller.
"""

from __future__ import annotations

import logging
import multiprocessing as mp
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import Any, Callable, Iterable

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


def pool(
    n_workers: int, initializer=None, initargs=(), start_method: str | None = None
) -> ProcessPoolExecutor:
    """Process pool; start_method overrides the global one (e.g. "spawn" for
    work that must not share state with this process, such as CUDA)."""
    return ProcessPoolExecutor(
        max(1, int(n_workers)),
        mp_context=mp_context(start_method),
        initializer=initializer,
        initargs=initargs,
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
) -> list:
    """Run func(*task) (or func(task) for non-tuple tasks) over tasks in a process
    pool; returns results (in task order if ordered). With n_workers <= 1 runs
    in-process (handy for debugging)."""
    tasks = list(tasks)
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
            if (i + 1) % step == 0:
                log.info(
                    "%s: %d/%d (%.0fs)", label, i + 1, len(tasks), time.time() - t0
                )
        return results

    with pool(min(n_workers, len(tasks)), initializer, tuple(initargs)) as ex:
        futs = {ex.submit(func, *call_args(t)): i for i, t in enumerate(tasks)}
        for k, f in enumerate(as_completed(futs)):
            results[futs[f]] = f.result()
            if (k + 1) % step == 0 or k + 1 == len(tasks):
                log.info(
                    "%s: %d/%d (%.0fs)", label, k + 1, len(tasks), time.time() - t0
                )
    return results
