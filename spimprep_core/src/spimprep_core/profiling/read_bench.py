"""Read benchmark for Blaze OME-TIFF sources (issue #111).

    python -m spimprep_core.profiling.read_bench SRC [--out report.json]

Measures how reading the source TIFFs behaves on a storage setup (local disk,
NFS, SMB), with the same reader the import uses (io.blaze_tif):

- ``open``: opening a stack (header parse, BlazeTiff) and a bare open + close;
- ``slab``: sequential throughput of one reader, slabs of 1-128 planes;
- ``scaling``: aggregate throughput with 1-64 concurrent readers (32-plane
  slabs), threads vs processes, handles kept open vs reopened per read;
- ``random_plane``: random single planes (the flatfield fit's pattern);
- ``rows``: a y window of each plane over a run of planes (overlap reads), as
  one read per plane, vs reading the whole planes;
- ``strided``: every k-th plane (binning), one read per plane vs whole slabs;
- ``warm``: re-reading data that was just read (OS cache);

each with CPU seconds per GB read (I/O-bound or CPU-bound).

Cold reads: every region is read at most once per run (a cursor walks the
files), and on platforms with ``os.posix_fadvise`` the pages read are dropped
from the client cache after each read. On Windows nothing is dropped, so run
it on files not read since boot (or larger than RAM). The server's cache (NFS,
SMB) is not controlled, which is why regions are not reused.

Runs on Linux, macOS and Windows (processes use spawn there).
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import random
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from ..io import blaze_tif
from ..io.blaze_tif import BlazeTiff

_FADVISE = hasattr(os, "posix_fadvise")


# ----------------------------------------------------------------------------
# worker side (module level: picklable for spawn)
def _drop(path: str, offset: int, nbytes: int) -> None:
    if not _FADVISE:
        return
    fd = os.open(path, os.O_RDONLY)
    try:
        os.posix_fadvise(fd, offset, nbytes, os.POSIX_FADV_DONTNEED)
    finally:
        os.close(fd)


def _read_range(path: str, offset: int, nbytes: int) -> None:
    buf = bytearray(nbytes)
    blaze_tif._read_exact(path, offset, memoryview(buf))


def _run_reads(reads, keep_open: int, start_at: float, deadline: float, drop: bool):
    """Do reads (path, offset, nbytes) in order until the deadline. Returns
    (bytes, n_reads, t_first, t_last, cpu_s, latencies)."""
    blaze_tif.KEEP_OPEN = keep_open
    now = time.time()
    if start_at > now:
        time.sleep(start_at - now)
    cpu0 = time.process_time() if not _threaded() else 0.0
    t_first = time.time()
    nbytes = n = 0
    lat = []
    for path, off, size in reads:
        if time.time() >= deadline:
            break
        t0 = time.perf_counter()
        _read_range(path, off, size)
        lat.append(time.perf_counter() - t0)
        if drop:
            _drop(path, off, size)
        nbytes += size
        n += 1
    t_last = time.time()
    blaze_tif.close_handles()
    cpu = time.process_time() - cpu0 if not _threaded() else 0.0
    return nbytes, n, t_first, t_last, cpu, lat


_TL = threading.local()


def _threaded() -> bool:
    return getattr(_TL, "threaded", False)


def _thread_reads(*args):
    _TL.threaded = True
    return _run_reads(*args)


# ----------------------------------------------------------------------------
class Cursor:
    """Hands out disjoint regions of the stacks, so nothing is read twice."""

    def __init__(self, stacks: list[BlazeTiff], seed: int = 0):
        self.stacks = stacks
        self.next_z = [0] * len(stacks)
        self.i = 0
        self.rng = random.Random(seed)
        self.wrapped = False

    def slab(self, planes: int):
        """(stack, z0) of the next unread run of `planes` planes, round robin
        over the stacks."""
        for _ in range(2 * len(self.stacks)):
            k = self.i % len(self.stacks)
            self.i += 1
            s = self.stacks[k]
            z0 = self.next_z[k]
            if z0 + planes <= s.nz:
                self.next_z[k] = z0 + planes
                return s, z0
        if planes > max(s.nz for s in self.stacks):
            raise ValueError(f"no stack has {planes} planes")
        # everything read once: start over (reads may now hit the server cache)
        self.wrapped = True
        self.next_z = [0] * len(self.stacks)
        return self.slab(planes)


def slab_read(s: BlazeTiff, z0: int, planes: int):
    """(path, offset, nbytes) of planes [z0, z0 + planes) as one read."""
    n = (planes - 1) * s.stride + s.plane_nbytes
    return (s.path, s._predicted_offset(z0), n)


def plane_rows(s: BlazeTiff, z: int, y0: int, y1: int):
    row = s.plane_nbytes // s.plane_shape[0]
    return (s.path, s._predicted_offset(z) + y0 * row, (y1 - y0) * row)


def _summary(results, label: dict, wall: float | None = None) -> dict:
    nbytes = sum(r[0] for r in results)
    n = sum(r[1] for r in results)
    t0 = min(r[2] for r in results)
    t1 = max(r[3] for r in results)
    wall = wall if wall is not None else max(t1 - t0, 1e-9)
    lat = np.concatenate([np.asarray(r[5], float) for r in results]) if n else []
    out = dict(label)
    out.update(
        gb=round(nbytes / 1e9, 3),
        reads=n,
        seconds=round(wall, 2),
        gb_s=round(nbytes / 1e9 / wall, 3),
        read_ms_p50=round(float(np.median(lat)) * 1e3, 2) if n else None,
        read_ms_p90=round(float(np.percentile(lat, 90)) * 1e3, 2) if n else None,
        read_mb=round(nbytes / max(n, 1) / 1e6, 2),
    )
    return out


class Bench:
    def __init__(self, stacks, seconds: float, max_gb: float, drop: bool, log):
        self.stacks = stacks
        self.cursor = Cursor(stacks)
        self.seconds = seconds
        self.max_gb = max_gb
        self.drop = drop and _FADVISE
        self.log = log
        self.nz = min(s.nz for s in stacks)  # longest run every stack has

    def take(self, planes: int, max_gb: float | None = None) -> list:
        """Disjoint slab reads of `planes` planes worth max_gb."""
        budget = (max_gb or self.max_gb) * 1e9
        reads, total = [], 0
        while total < budget:
            s, z0 = self.cursor.slab(planes)
            r = slab_read(s, z0, planes)
            reads.append(r)
            total += r[2]
        return reads

    def run(self, per_worker: list, mode: str, keep_open: int, label: dict):
        """Run per_worker read lists in `len(per_worker)` threads or processes."""
        n = len(per_worker)
        if mode == "threads":
            cpu0 = time.process_time()
            start_at = time.time() + 0.05
            deadline = start_at + self.seconds
            with ThreadPoolExecutor(n) as ex:
                futs = [
                    ex.submit(
                        _thread_reads, r, keep_open, start_at, deadline, self.drop
                    )
                    for r in per_worker
                ]
                res = [f.result() for f in futs]
            cpu = time.process_time() - cpu0
        else:
            from .. import parallel

            ctx = parallel.mp_context()
            delay = 0.5 if ctx.get_start_method() == "fork" else 3.0 + 0.1 * n
            start_at = time.time() + delay
            deadline = start_at + self.seconds
            from concurrent.futures import ProcessPoolExecutor

            with ProcessPoolExecutor(n, mp_context=ctx) as ex:
                futs = [
                    ex.submit(_run_reads, r, keep_open, start_at, deadline, self.drop)
                    for r in per_worker
                ]
                res = [f.result() for f in futs]
            cpu = sum(r[4] for r in res)
        out = _summary(res, label)
        out["cpu_s_per_gb"] = round(cpu / max(out["gb"], 1e-9), 2)
        out["cursor_wrapped"] = self.cursor.wrapped
        self.log(out)
        return out

    def split(self, reads: list, n: int) -> list:
        return [reads[i::n] for i in range(n)]

    # ------------------------------------------------------------------
    def open_costs(self, n_files: int) -> list:
        out = []
        if FIRST_OPEN:
            t = FIRST_OPEN
            out.append(
                dict(
                    test="open",
                    what="BlazeTiff, first open (uncached; one at a time)",
                    files=len(t),
                    ms_p50=round(float(np.median(t)) * 1e3, 2),
                    ms_p90=round(float(np.percentile(t, 90)) * 1e3, 2),
                    ms_max=round(float(np.max(t)) * 1e3, 2),
                    seconds_total=round(float(np.sum(t)), 1),
                )
            )
        paths = [s.path for s in self.stacks][:n_files]
        t = []
        for p in paths:
            t0 = time.perf_counter()
            BlazeTiff(p)
            t.append(time.perf_counter() - t0)
        out.append(
            dict(
                test="open",
                what="BlazeTiff again (header + layout check, metadata cached)",
                files=len(t),
                ms_p50=round(float(np.median(t)) * 1e3, 2),
                ms_max=round(float(np.max(t)) * 1e3, 2),
            )
        )
        t = []
        for _ in range(5):
            for p in paths:
                t0 = time.perf_counter()
                fh = blaze_tif._open(p)
                blaze_tif._close(fh)
                t.append(time.perf_counter() - t0)
        out.append(
            dict(
                test="open",
                what="open + close (per-read reopen cost)",
                files=len(paths),
                ms_p50=round(float(np.median(t)) * 1e3, 3),
                ms_p90=round(float(np.percentile(t, 90)) * 1e3, 3),
            )
        )
        for o in out:
            self.log(o)
        return out

    def slab_sizes(self, sizes) -> list:
        return [
            self.run(
                [self.take(p)],
                "threads",
                blaze_tif.KEEP_OPEN or 16,
                dict(test="slab", planes=p, readers=1),
            )
            for p in sizes
        ]

    def scaling(self, levels, modes, keeps, planes: int = 32) -> list:
        out = []
        for mode in modes:
            for keep in keeps:
                for n in levels:
                    reads = self.take(planes, self.max_gb * max(1, n / 8))
                    out.append(
                        self.run(
                            self.split(reads, n),
                            mode,
                            keep,
                            dict(
                                test="scaling",
                                mode=mode,
                                keep_open=bool(keep),
                                readers=n,
                                planes=planes,
                            ),
                        )
                    )
        return out

    def random_planes(self, levels, n_planes: int = 2000, seed: int = 1) -> list:
        rng = random.Random(seed)
        out = []
        for n in levels:
            reads = []
            for _ in range(n_planes):
                s = rng.choice(self.stacks)
                reads.append(slab_read(s, rng.randrange(s.nz), 1))
            out.append(
                self.run(
                    self.split(reads, n),
                    "threads" if n == 1 else "processes",
                    16,
                    dict(test="random_plane", readers=n),
                )
            )
        return out

    def rows(self, heights, run: int = 64, readers: int = 16) -> list:
        """Each task: a y window of `h` rows of `run` consecutive planes, one
        read per plane; vs. the whole planes as one slab read."""
        run = min(run, self.nz)
        out = []
        for h in heights:
            reads = []
            for _ in range(readers * 4):
                s, z0 = self.cursor.slab(run)
                hh = min(h, s.plane_shape[0])
                y0 = (s.plane_shape[0] - hh) // 2
                reads += [plane_rows(s, z, y0, y0 + hh) for z in range(z0, z0 + run)]
            res = self.run(
                self.split(reads, readers),
                "processes",
                16,
                dict(test="rows", rows=h, run=run, readers=readers),
            )
            # useful throughput of the same windows if whole slabs were read
            out.append(res)
        reads = [slab_read(*self.cursor.slab(run), run) for _ in range(readers * 4)]
        out.append(
            self.run(
                self.split(reads, readers),
                "processes",
                16,
                dict(test="rows", rows="all (one slab read)", run=run, readers=readers),
            )
        )
        return out

    def strided(self, steps, run: int = 128, readers: int = 16) -> list:
        run = min(run, self.nz)
        out = []
        for k in steps:
            reads = []
            for _ in range(readers * 4):
                s, z0 = self.cursor.slab(run)
                reads += [slab_read(s, z, 1) for z in range(z0, z0 + run, k)]
            r = self.run(
                self.split(reads, readers),
                "processes",
                16,
                dict(test="strided", every=k, run=run, readers=readers),
            )
            # time per plane kept vs reading the whole run (slab) for it
            out.append(r)
        return out

    def warm(self, readers: int = 16, planes: int = 32) -> list:
        reads = self.take(planes, min(self.max_gb, 8))
        drop = self.drop
        self.drop = False
        try:
            cold = self.run(
                self.split(reads, readers),
                "processes",
                16,
                dict(test="warm", read="first (cold)", readers=readers),
            )
            warm = self.run(
                self.split(reads, readers),
                "processes",
                16,
                dict(test="warm", read="second (cached)", readers=readers),
            )
        finally:
            self.drop = drop
            if drop:
                for p, off, n in reads:
                    _drop(p, off, n)
        return [cold, warm]


# ----------------------------------------------------------------------------
def environment(src: Path) -> dict:
    info = dict(
        platform=platform.platform(),
        python=sys.version.split()[0],
        cpus=os.cpu_count(),
        affinity=(
            len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None
        ),
        source=str(src),
        posix_fadvise=_FADVISE,
        preadv=blaze_tif._PREADV,
    )
    try:
        import psutil

        vm = psutil.virtual_memory()
        info.update(
            ram_gb=round(vm.total / 1e9, 1), ram_free_gb=round(vm.available / 1e9, 1)
        )
    except ImportError:
        pass
    if sys.platform.startswith("linux"):
        # filesystem type and mount options of the source
        best = ("", "", "")
        try:
            for line in Path("/proc/mounts").read_text().splitlines():
                dev, mnt, fs, opts = line.split()[:4]
                if str(src.resolve()).startswith(mnt) and len(mnt) > len(best[0]):
                    best = (mnt, fs, opts)
        except OSError:
            pass
        info.update(mount=best[0], fs=best[1], mount_options=best[2])
    return info


FIRST_OPEN: list = []  # seconds per stack of the first (uncached) open


def find_stacks(src: Path, max_files: int, pattern: str) -> list[BlazeTiff]:
    files = sorted(p for p in src.glob(pattern) if p.is_file())
    if not files:
        raise SystemExit(f"no files matching {pattern!r} in {src}")
    if max_files and len(files) > max_files:
        idx = np.linspace(0, len(files) - 1, max_files).round().astype(int)
        files = [files[i] for i in sorted(set(idx))]
    stacks, first_open = [], []
    for f in files:
        t0 = time.perf_counter()
        stacks.append(BlazeTiff(str(f)))
        first_open.append(time.perf_counter() - t0)
    FIRST_OPEN[:] = first_open
    slow = [s.path for s in stacks if not s.fast]
    if slow:
        raise SystemExit(f"not a regular Blaze layout (fast path): {slow[:3]}")
    return stacks


def markdown(rows: list) -> str:
    lines = []
    tests = {}
    for r in rows:
        tests.setdefault(r["test"], []).append(r)
    for t, rs in tests.items():
        cols = [k for k in rs[0] if k != "test"]
        for r in rs[1:]:
            cols += [k for k in r if k not in cols and k != "test"]
        lines.append(f"\n**{t}**\n")
        lines.append("| " + " | ".join(cols) + " |")
        lines.append("|" + "---|" * len(cols))
        for r in rs:
            lines.append("| " + " | ".join(str(r.get(c, "")) for c in cols) + " |")
    return "\n".join(lines)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(
        prog="python -m spimprep_core.profiling.read_bench",
        description=__doc__.split("\n\n")[0],
    )
    p.add_argument("src", type=Path, help="folder of Blaze *.ome.tif stacks")
    p.add_argument("--out", type=Path, help="JSON report (default: print only)")
    p.add_argument("--pattern", default="*.ome.tif")
    p.add_argument("--max-files", type=int, default=0, help="use at most N stacks")
    p.add_argument(
        "--seconds", type=float, default=15.0, help="time limit of each measurement"
    )
    p.add_argument(
        "--max-gb", type=float, default=4.0, help="data per measurement (x readers/8)"
    )
    p.add_argument("--readers", default="1,2,4,8,16,32,48,64")
    p.add_argument("--modes", default="processes,threads")
    p.add_argument(
        "--tests",
        default="open,slab,scaling,random_plane,rows,strided,warm",
        help="comma-separated subset",
    )
    p.add_argument("--no-drop", action="store_true", help="don't drop read pages")
    p.add_argument("--label", default="", help="scenario label stored in the report")
    a = p.parse_args(argv)

    tests = set(a.tests.split(","))
    levels = [int(v) for v in a.readers.split(",") if v]
    stacks = find_stacks(a.src, a.max_files, a.pattern)
    rows: list = []
    report = dict(
        label=a.label,
        started=time.strftime("%Y-%m-%dT%H:%M:%S"),
        environment=environment(a.src),
        stacks=dict(
            n=len(stacks),
            plane_shape=list(stacks[0].plane_shape),
            nz=[s.nz for s in stacks][:3],
            plane_mb=round(stacks[0].plane_nbytes / 1e6, 3),
            gb=round(sum(s.nz * s.plane_nbytes for s in stacks) / 1e9, 1),
        ),
        args={k: str(v) for k, v in vars(a).items()},
        results=rows,
    )
    print(json.dumps({k: report[k] for k in ("environment", "stacks")}, indent=1))

    def log(r):
        print(json.dumps(r), flush=True)

    b = Bench(stacks, a.seconds, a.max_gb, not a.no_drop, log)

    def save():
        if a.out:
            a.out.parent.mkdir(parents=True, exist_ok=True)
            a.out.write_text(json.dumps(report, indent=1))

    if "open" in tests:
        rows += b.open_costs(min(len(stacks), 64))
        save()
    if "slab" in tests:
        nz = min(s.nz for s in stacks)
        rows += b.slab_sizes([p for p in (1, 8, 32, 128) if p <= nz])
        save()
    if "scaling" in tests:
        rows += b.scaling(levels, a.modes.split(","), [16, 0])
        save()
    if "random_plane" in tests:
        rows += b.random_planes([1, 16])
        save()
    if "rows" in tests:
        rows += b.rows([64, 256])
        save()
    if "strided" in tests:
        rows += b.strided([1, 2, 4, 8])
        save()
    if "warm" in tests:
        rows += b.warm()
        save()
    report["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    report["cursor_wrapped"] = b.cursor.wrapped
    save()
    print(markdown(rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
