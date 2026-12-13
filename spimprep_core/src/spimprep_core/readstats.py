"""Read accounting: what each step reads, and how.

Off unless the environment variable SPIMPREP_READ_STATS names a directory.
Then every process (the main one and the pool workers, forked or spawned)
counts, per step:

- ``tiff_read`` / ``tiff_open``: reads from the source TIFFs (io.blaze_tif),
  with the time spent opening files and reading;
- ``store_get``: reads from the zarr stores (whole files and byte ranges, i.e.
  shard chunks; ``store_index`` are the shard index reads), with bytes as
  stored (compressed) and the time spent in the read;
- ``tile_request``: what callers asked for from the tile arrays (TileArray,
  CachedTileReader), as uncompressed bytes, with the time spent serving it
  (read, decode, flatfield);
- ``chunk_decoded``: the uncompressed bytes of the zarr chunks those requests
  touched (what zarr decodes for them).

Comparing these shows each step's read amplification, e.g. a step that asks for
a few planes but reads whole shards. Counters go to
``SPIMPREP_READ_STATS/<pid>-<n>.json``: pool workers write theirs when they
exit, the main process at the end of each step (``step()``). Summarise with
``python -m spimprep_core.readstats DIR``.

The step label is ``SPIMPREP_READ_STEP`` (set by ``step()``), so workers
started inside a step are counted under it.
"""

from __future__ import annotations

import json
import os
import threading
import time
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path

ENV = "SPIMPREP_READ_STATS"
STEP_ENV = "SPIMPREP_READ_STEP"

_LOCK = threading.Lock()
# step -> kind -> [calls, bytes, seconds]
_COUNTS: dict = defaultdict(lambda: defaultdict(lambda: [0, 0, 0.0]))
_STATE = {"installed": False, "finalizer": False, "seq": 0}


def enabled() -> bool:
    return bool(os.environ.get(ENV))


def _step() -> str:
    return os.environ.get(STEP_ENV) or "other"


def add(kind: str, nbytes: int = 0, seconds: float = 0.0, calls: int = 1) -> None:
    """Count calls / bytes / seconds of kind under the current step."""
    if not enabled():
        return
    with _LOCK:
        c = _COUNTS[_step()][kind]
        c[0] += calls
        c[1] += int(nbytes)
        c[2] += seconds
    _ensure_finalizer()


def _ensure_finalizer() -> None:
    """In pool workers, dump the counters when the worker exits."""
    if _STATE["finalizer"]:
        return
    import multiprocessing as mp

    if mp.parent_process() is None:
        return  # the main process dumps at the end of each step
    from multiprocessing import util

    _STATE["finalizer"] = True
    util.Finalize(None, dump, exitpriority=10)


def _reset_after_fork() -> None:
    _COUNTS.clear()
    _STATE["finalizer"] = False


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_reset_after_fork)


def dump() -> None:
    """Write (and clear) this process's counters to SPIMPREP_READ_STATS."""
    d = os.environ.get(ENV)
    if not d:
        return
    with _LOCK:
        data = {
            s: {k: list(v) for k, v in kinds.items()} for s, kinds in _COUNTS.items()
        }
        _COUNTS.clear()
        _STATE["seq"] += 1
        seq = _STATE["seq"]
    if not data:
        return
    Path(d).mkdir(parents=True, exist_ok=True)
    path = Path(d) / f"{os.getpid()}-{time.time_ns()}-{seq}.json"
    path.write_text(json.dumps({"pid": os.getpid(), "steps": data}))


@contextmanager
def step(name: str):
    """Count reads of this process, and of pools started inside, under name."""
    if not enabled():
        yield
        return
    install()
    dump()  # whatever was counted before belongs to the previous label
    old = os.environ.get(STEP_ENV)
    os.environ[STEP_ENV] = name
    try:
        yield
    finally:
        dump()
        if old is None:
            os.environ.pop(STEP_ENV, None)
        else:
            os.environ[STEP_ENV] = old


def chunk_bytes(sel, shape, chunks, itemsize: int) -> int:
    """Uncompressed bytes of the chunks a selection (slices/ints per axis, all
    axes) touches: what zarr decodes to serve it."""
    import numpy as np

    total = itemsize
    for s_, n, c in zip(sel, shape, chunks):
        if isinstance(s_, slice):
            a, b, st = s_.indices(n)
            idx = np.arange(a, b, st)
        else:
            idx = np.array([int(s_) % n])
        if idx.size == 0:
            return 0
        ids = np.unique(idx // c)
        total *= int(sum(min(c, n - i * c) for i in ids))
    return total


def request(sel, shape, chunks, itemsize: int, nbytes: int, seconds: float):
    """A tile array read: nbytes returned (tile_request), and the chunk bytes
    decoded for it (chunk_decoded)."""
    if not enabled():
        return
    add("tile_request", nbytes, seconds)
    add("chunk_decoded", chunk_bytes(sel, shape, chunks, itemsize))


# ----------------------------------------------------------------------------
def install() -> None:
    """Count zarr store reads (LocalStore's file reads). Idempotent; a no-op
    unless enabled."""
    if _STATE["installed"] or not enabled():
        return
    _STATE["installed"] = True
    try:
        import zarr.storage._local as local
        from zarr.abc.store import SuffixByteRequest
    except ImportError:  # other zarr versions: no store counts
        return
    orig = local._get

    def _get(path, prototype, byte_range):
        t0 = time.perf_counter()
        buf = orig(path, prototype, byte_range)
        kind = (
            "store_index" if isinstance(byte_range, SuffixByteRequest) else "store_get"
        )
        add(kind, len(buf) if buf is not None else 0, time.perf_counter() - t0)
        return buf

    local._get = _get


if enabled():
    install()


# ----------------------------------------------------------------------------
def load(d) -> dict:
    """step -> kind -> [calls, bytes, seconds], summed over all files in d."""
    tot: dict = defaultdict(lambda: defaultdict(lambda: [0, 0, 0.0]))
    pids: dict = defaultdict(set)
    for f in sorted(Path(d).glob("*.json")):
        rec = json.loads(f.read_text())
        for s, kinds in rec["steps"].items():
            pids[s].add(rec["pid"])
            for k, (n, b, t) in kinds.items():
                c = tot[s][k]
                c[0] += n
                c[1] += b
                c[2] += t
    return {s: dict(v, processes=len(pids[s])) for s, v in tot.items()}


def summary_rows(stats: dict) -> list[dict]:
    rows = []
    for s, kinds in stats.items():
        req = kinds.get("tile_request", [0, 0, 0])
        for k, v in sorted(kinds.items()):
            if k == "processes":
                continue
            n, b, t = v
            row = dict(
                step=s,
                kind=k,
                calls=n,
                gb=round(b / 1e9, 3),
                mean_kb=round(b / max(n, 1) / 1e3, 1),
                seconds=round(t, 1),
                processes=kinds["processes"],
            )
            if k in ("chunk_decoded", "tiff_read") and req[1]:
                row["x_requested"] = round(b / req[1], 2)
            rows.append(row)
    return rows


def main(argv=None) -> int:
    import argparse

    p = argparse.ArgumentParser(
        prog="python -m spimprep_core.readstats",
        description="Summarise read accounting (SPIMPREP_READ_STATS) per step.",
    )
    p.add_argument("dir")
    p.add_argument("--json", help="also write the rows to this JSON file")
    a = p.parse_args(argv)
    rows = summary_rows(load(a.dir))
    cols = ["step", "kind", "calls", "gb", "mean_kb", "seconds", "x_requested"]
    print("| " + " | ".join(cols) + " |")
    print("|" + "---|" * len(cols))
    for r in rows:
        print("| " + " | ".join(str(r.get(c, "")) for c in cols) + " |")
    if a.json:
        Path(a.json).write_text(json.dumps(rows, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
