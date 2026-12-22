"""Import overlapped with the flatfield fit and registration (import.overlap).

For sources on network storage the import runs at the storage's read limit, and
the flatfield fit and registration only started after it. With import.overlap
they run while the import keeps reading, and give the same results:

1. Up front, the import pool reads the planes the flatfield fit samples
   (flatfield.sample_index, reduced as the fit reduces them) and the planes
   channel scoring reads (channels.scoring_plan, kept in WORK/prefetch.zarr),
   from the source files.
2. Then it imports the tiles one after another (all channels and planes of a
   tile before the next), instead of plane rows across all tiles.
3. Meanwhile a thread fits the flatfield on the sampled planes (as soon as
   they are in), scores the channels on the prefetched planes (the same values
   as reading them from raw.zarr), and then, as tiles finish, computes their
   background-check means and registers every candidate pair whose two tiles
   are in (stitching.mvstitcher.PairwisePrecompute).
4. After the import, the register step runs as usual on these results: the
   background check decides which tiles are registered, registration.register
   builds its graph over those, takes their pairwise results from step 3
   (computing any it lacks), filters by quality and optimises globally; tile
   gains follow.

Every result is the same as with the steps run one after another (step 3
computes exactly what the steps would; pairs with background tiles are
registered but not used). The planes read in step 1 are read again by the
import (~2% more reads on the reference whole brain).
"""

from __future__ import annotations

import json
import logging
import os
import queue
import shutil
import sys
import threading
import time
from concurrent.futures import as_completed
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import zarr

from .. import events, parallel
from ..config import n_workers
from ..tiles import PlaneSource
from ..zarr_utils import create_array
from . import channels as channel_scoring
from . import flatfield as flatfield_step
from . import import_tiles
from . import register as register_step

log = logging.getLogger("spimprep")

PREFETCH_ZARR = "prefetch.zarr"
OVERLAP_JSON = "qc/overlap.json"


# filesystem types (Linux /proc/mounts, macOS mount) of network or cluster
# storage, where the import waits on reads
NETWORK_FS = {
    "nfs",
    "nfs4",
    "cifs",
    "smb",
    "smb3",
    "smbfs",
    "ncpfs",
    "afs",
    "ceph",
    "glusterfs",
    "lustre",
    "gpfs",
    "beegfs",
    "webdav",
    "davfs",
    "fuse.sshfs",
    "fuse.rclone",
    "fuse.s3fs",
    "fuse.davfs2",
    "fuse.glusterfs",
    "fuse.cephfs",
}


def _mount_fstype(path: str, mounts) -> str | None:
    """Filesystem type of the mount holding path, from (mount point, type)
    pairs (the longest mount point that contains path)."""
    best, fstype = -1, None
    for point, typ in mounts:
        p = point.rstrip("/") or "/"
        if path == p or path.startswith(p.rstrip("/") + "/") or p == "/":
            if len(p) >= best:  # a later mount on the same point shadows
                best, fstype = len(p), typ
    return fstype


def _linux_mounts(text: str) -> list:
    out = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 3:
            # mount points escape spaces etc. as octal (\040)
            point = parts[1].encode().decode("unicode_escape")
            out.append((point, parts[2]))
    return out


def _macos_mounts(text: str) -> list:
    """`mount` output: "dev on /point (type, options...)"."""
    out = []
    for line in text.splitlines():
        if " on " in line and " (" in line:
            point = line.split(" on ", 1)[1].rsplit(" (", 1)[0]
            typ = line.rsplit(" (", 1)[1].split(",")[0].rstrip(")").strip()
            out.append((point, typ))
    return out


def _windows_remote(path: str) -> bool | None:
    if path.startswith("\\\\") or path.startswith("//"):
        return True  # UNC path: \\server\share
    drive = os.path.splitdrive(path)[0]
    if not drive:
        return None
    import ctypes

    DRIVE_REMOTE = 4
    return ctypes.windll.kernel32.GetDriveTypeW(drive + "\\") == DRIVE_REMOTE


def is_network_path(path) -> bool | None:
    """Whether path is on network storage (NFS, SMB, ...); None if unknown."""
    try:
        p = os.path.realpath(str(path))
        if sys.platform.startswith("win"):
            return _windows_remote(p)
        if sys.platform.startswith("linux"):
            mounts = _linux_mounts(Path("/proc/mounts").read_text())
        elif sys.platform == "darwin":
            import subprocess

            text = subprocess.run(
                ["/sbin/mount"], capture_output=True, text=True, timeout=10
            ).stdout
            mounts = _macos_mounts(text)
        else:
            return None
        fstype = _mount_fstype(p, mounts)
        return None if fstype is None else fstype.lower() in NETWORK_FS
    except Exception as e:  # noqa: BLE001 - detection is best effort
        log.debug("could not tell whether %s is on network storage: %s", path, e)
        return None


def enabled(cfg: dict, src_dir=None) -> bool:
    """import.overlap: true / false, or auto: on when the source folder is on
    network storage (there the import waits on reads and the overlapped work
    fits alongside it; from local disks the import is short and CPU-bound, and
    the overlap made a whole brain 15% slower)."""
    v = (cfg.get("import") or {}).get("overlap", "auto")
    if isinstance(v, str) and v.lower() == "auto":
        net = is_network_path(src_dir) if src_dir is not None else None
        log.info(
            "import.overlap auto: source %s -> %s",
            {True: "on network storage", False: "on local storage"}.get(
                net, "storage type unknown"
            ),
            "on" if net else "off",
        )
        return bool(net)
    if isinstance(v, str):
        if v.lower() in ("true", "on", "yes", "1"):
            return True
        if v.lower() in ("false", "off", "no", "0", ""):
            return False
        raise ValueError(f"import.overlap: {v!r} (auto, true or false)")
    return bool(v)


def supported(cfg: dict) -> tuple[bool, str]:
    """Whether the overlapped import can run with these settings (else the
    steps run one after another)."""
    fcfg = cfg.get("flatfield") or {}
    if fcfg.get("enabled", True) and flatfield_step.write_corrected(cfg):
        return False, "flatfield.write_corrected writes the corrected tiles first"
    return True, ""


# ---------------------------------------------------------------------------
# pool tasks: import slabs (import_tiles._import_slab) and prefetched planes
# ---------------------------------------------------------------------------

_W: dict = {}


def _init(import_args, store_path, store_index, ff_planes, prefactor, n_ch):
    import_tiles._init_worker(*import_args)
    _W.update(
        store_path=store_path,
        store=None,
        index={tuple(tz): k for k, tz in enumerate(store_index)},
        ff=set(map(tuple, ff_planes)),
        prefactor=prefactor,
        n_ch=n_ch,
    )


def _plane(t: int, z: int):
    """Plane z of tile t, all channels, as the import writes it to raw.zarr:
    stored in the plane store if channel scoring reads it; returned reduced
    (one per channel) if the flatfield fit samples it."""
    w = import_tiles._W
    planes = []
    for c in range(_W["n_ch"]):
        p = w["readers"][(t, c)].read(z, z + 1)
        if w["rescale"] != 1.0:
            p = (p * np.float32(w["rescale"])).astype(np.uint16)
        planes.append(p[0])
    x = np.stack(planes)
    k = _W["index"].get((t, z))
    if k is not None:
        if _W["store"] is None:
            _W["store"] = zarr.open_array(_W["store_path"], mode="r+")
        _W["store"][k] = x
    if (t, z) in _W["ff"]:
        return [flatfield_step.reduce_plane(p, _W["prefactor"]) for p in x]
    return None


def _task(kind: str, a: int, b: int, c: int = 0):
    if kind == "plane":
        return _plane(a, b)
    return import_tiles._import_slab(a, b, c)


# ---------------------------------------------------------------------------
# the thread working alongside the import
# ---------------------------------------------------------------------------


@dataclass
class Overlap:
    """What the thread computed (register_step.register's `pre`) and when."""

    scores: dict | None = None
    tile_means: dict = field(default_factory=dict)
    pairwise: object = None
    stats: dict = field(default_factory=dict)


class _Worker(threading.Thread):
    def __init__(self, work, cfg, layout, shape, ff_index, store_path, store_index):
        super().__init__(name="spimprep-overlap", daemon=True)
        self.work, self.cfg, self.layout, self.shape = Path(work), cfg, layout, shape
        self.ff_index, self.store_path, self.store_index = (
            ff_index,
            store_path,
            store_index,
        )
        self.samples: dict = {}
        self.planes_in = threading.Event()
        self.tiles: queue.Queue = queue.Queue()
        self.out = Overlap()
        self.error: BaseException | None = None
        self.t0 = time.time()

    def _mark(self, name: str) -> None:
        self.out.stats[name] = round(time.time() - self.t0, 1)

    # called from the import loop
    def planes_done(self, samples: dict) -> None:
        self.samples = samples
        self.planes_in.set()

    def tile_done(self, t: int) -> None:
        self.tiles.put(t)

    def import_done(self) -> None:
        self.tiles.put(None)

    def run(self) -> None:
        try:
            self._run()
        except BaseException as e:  # noqa: BLE001 - re-raised by the caller
            self.error = e
            log.exception("overlapped registration failed")

    def _run(self) -> None:
        cfg, work = self.cfg, self.work
        self.planes_in.wait()
        self._mark("planes_in_s")
        if cfg["flatfield"].get("enabled", True):
            samples, ff_index = self.samples, self.ff_index
            t = time.time()
            flatfield_step.fit(
                work,
                cfg,
                samples=lambda c: np.stack([samples[tz][c] for tz in ff_index]),
            )
            self.out.stats["flatfield_fit_s"] = round(time.time() - t, 1)
        self.samples = {}
        self._mark("flatfield_done_s")

        src = flatfield_step.tile_source(work, cfg)
        psrc = PlaneSource(
            path=src.path,
            correction=src.correction,
            planes=str(self.store_path),
            index=tuple(self.store_index),
            shape=tuple(self.shape),
        )
        self.out.scores = channel_scoring.score_channels(
            psrc, self.layout, cfg, workers=1
        )
        reg_channel = int(self.out.scores["selected_index"])
        self._mark("scoring_done_s")

        rcfg = cfg["registration"]
        n_t = self.layout.n_tiles
        background = rcfg.get("exclude_background_tiles", True) and n_t >= int(
            rcfg.get("exclude_background_min_tiles", 8)
        )
        pre = None
        if rcfg.get("backend", "multiview-stitcher") == "multiview-stitcher":
            from ..stitching.mvstitcher import PairwisePrecompute

            tiles = register_step.tileset(work, cfg, self.layout)
            pre = PairwisePrecompute(tiles, reg_channel, rcfg)
            self.out.pairwise = pre
            self.out.stats["candidate_pairs"] = len(pre.edges)
        arr = src.open()
        done: set = set()
        finished = False
        n_during = 0
        while True:
            # take every tile finished so far (block only when nothing to do)
            ready = pre.ready(done) if pre is not None else []
            block = not ready and not finished
            while True:
                try:
                    t = self.tiles.get(block=block)
                except queue.Empty:
                    break
                block = False
                if t is None:
                    finished = True
                    self._mark("import_done_s")
                    continue
                done.add(t)
                if background:
                    self.out.tile_means[t] = register_step.tile_mean(
                        arr, t, reg_channel
                    )
            ready = pre.ready(done) if pre is not None else []
            if ready:
                pre.compute(ready[: pre.n_parallel])
                if not finished:
                    n_during = len(pre.results)
                continue
            if finished:
                break
        self._mark("done_s")
        if pre is not None:
            self.out.stats.update(
                pairs_during_import=n_during,
                pairs_computed=len(pre.results),
                pairwise_seconds=round(pre.seconds, 1),
            )


# ---------------------------------------------------------------------------


def import_overlapped(src_dir, work, cfg: dict) -> tuple:
    """Import with the flatfield fit, channel scoring, background check and
    pairwise registrations alongside (see the module docstring). Returns
    (layout, Overlap); pass the Overlap to register_step.register as `pre`.
    The flatfield models are written; the register step is still to run."""
    work = Path(work)
    # the overlapped import fills raw.zarr (run_all turns it off for direct)
    plan = import_tiles.plan_import(src_dir, work, cfg, mode="copy")
    layout = plan.layout
    n_t, n_c = layout.n_tiles, layout.n_channels
    nz, ny, nx = layout.shape_zyx
    shape = (n_t, n_c, nz, ny, nx)
    fcfg = cfg["flatfield"]
    ff_index = []
    if fcfg.get("enabled", True):
        ff_index = flatfield_step.sample_index(
            n_t, nz, int(fcfg.get("max_n_images", 5000))
        )
    sc_planes = sorted(
        channel_scoring.scoring_planes(channel_scoring.scoring_plan(layout, cfg, shape))
    )
    store_path = work / PREFETCH_ZARR
    create_array(
        store_path,
        (max(1, len(sc_planes)), n_c, ny, nx),
        (1, n_c, ny, nx),
    )
    planes = sorted(set(ff_index) | set(sc_planes))
    plane_tasks = [("plane", t, z, 0) for t, z in planes]
    import_tasks = plan.tasks("tile")
    imports = [("import", k) + tuple(t) for k, t in enumerate(import_tasks)]
    # the planes first: mixing them into the import gave the same total on
    # NFS (the server's cost of random single-plane reads stays the same)
    tasks = plane_tasks + imports
    left = {t: 0 for t in range(n_t)}
    for t, _, _ in import_tasks:
        left[t] += 1
    log.info(
        "overlapped import: %d planes (%d flatfield samples, %d for "
        "channel scoring) first, then %d tiles one after another",
        len(planes),
        len(ff_index),
        len(sc_planes),
        n_t,
    )

    worker = _Worker(work, cfg, layout, shape, ff_index, store_path, sc_planes)
    samples: dict = {}
    results: list = [None] * len(import_tasks)
    n_planes_left = len(plane_tasks)
    t0 = time.time()
    t_planes = None
    n_workers_ = max(1, min(n_workers(cfg), len(tasks)))
    initargs = (
        plan.initargs,
        str(store_path),
        sc_planes,
        ff_index,
        int(fcfg.get("downsample", 4)),
        n_c,
    )
    events.progress(0, len(import_tasks), "tile slabs")
    n_done = 0
    with parallel.pool(n_workers_, _init, initargs) as ex:
        futs = {ex.submit(_task, *task[:1], *task[-3:]): task for task in tasks}
        # the thread starts after the pool's workers exist (fork: no threads
        # other than the pool's own while forking)
        worker.start()
        if not plane_tasks:
            t_planes = 0.0
            worker.planes_done(samples)
        for f in as_completed(futs):
            task = futs[f]
            res = f.result()
            if task[0] == "plane":
                _, t, z, _ = task
                if res is not None:
                    samples[(t, z)] = res
                n_planes_left -= 1
                if n_planes_left == 0:
                    t_planes = time.time() - t0
                    log.info("read %d planes in %.1fs", len(planes), t_planes)
                    worker.planes_done(samples)
                continue
            k = task[1]
            results[k] = res
            n_done += 1
            events.progress(n_done, len(import_tasks), "tile slabs")
            t = import_tasks[k][0]
            left[t] -= 1
            if left[t] == 0:
                worker.tile_done(t)
            if n_done % max(1, len(import_tasks) // 20) == 0:
                log.info(
                    "import: %d/%d (%.0fs)",
                    n_done,
                    len(import_tasks),
                    time.time() - t0,
                )
    import_s = time.time() - t0
    worker.import_done()
    import_tiles.finish_import(
        work, layout, import_tasks, results, import_s, plan.saturation
    )
    tw = time.time()
    worker.join()
    if worker.error is not None:
        raise worker.error
    wait_s = time.time() - tw
    stats = dict(
        worker.out.stats,
        n_planes_read_first=len(planes),
        planes_s=None if t_planes is None else round(t_planes, 1),
        import_s=round(import_s, 1),
        wait_after_import_s=round(wait_s, 1),
    )
    worker.out.stats = stats
    log.info("overlapped import: %s", stats)
    shutil.rmtree(store_path, ignore_errors=True)
    (work / "qc").mkdir(exist_ok=True)
    (work / OVERLAP_JSON).write_text(json.dumps(stats, indent=1))
    return layout, worker.out
