"""Write an Imaris (.ims, HDF5) file from an OME-Zarr image.

Library function ``zarr_to_ims``; from the command line use
``spimprep convert in.ome.zarr out.ims`` (or ``--format imaris`` with ``run`` /
``fuse``). Pure Python dependencies only (numpy, zarr, h5py); runs on Linux,
macOS and Windows. Same writer as ``workflow/lib/ims_writer.py`` of the
Snakemake pipeline (the two produce identical files).

The layout mirrors files written by ImarisConvert 11:

- ``DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}/Data``: uint16,
  chunks (z, y, x) = (32, 128, 128), gzip level 2, no shuffle; arrays are
  zero-padded up to whole chunks, the real size is in the ``ImageSize{X,Y,Z}``
  attributes of the channel group.
- Pyramid: each level is the 2x2x2 mean of the previous one, truncated to an
  integer (exactly as ImarisConvert), with sizes ``floor(n / 2)``. Levels are
  added until a level fits in one chunk (``prod(size) <= prod(chunks)``).
  Strongly anisotropic dimensions are not halved until the other dimensions
  catch up (voxel size < 2 x the smallest voxel size).
- Per level and channel: ``Histogram`` (256 bins) and ``Histogram1024``
  datasets over [0, max] with bin = value * nbins // (max + 1), and
  ``HistogramMin/Max(1024)`` attributes; computed over the unpadded voxels.
- ``DataSetInfo`` groups (Image, Imaris, ImarisDataSet, Log, TimeInfo,
  Channel {c}) and an RGBA ``Thumbnail`` (max 256 px). Attributes are stored
  as arrays of single characters, as Imaris expects.

Speed: the full-resolution level is read, histogrammed and gzip-compressed by a
pool of worker processes (zarr-python 3 and np.bincount do not scale with
threads); the worker results are written with ``write_direct_chunk`` (HDF5 has a
single writer). Workers place the decoded slab in shared memory, from which the
main process computes the lower resolution levels and compresses them with
threads (zlib releases the GIL).

Write to local disk: ``staging_dir`` writes the file there first and then
copies it to the final location in one sequential pass, which is much faster
than writing HDF5 over NFS.
"""

from __future__ import annotations

import datetime
import json
import logging
import math
import mmap
import os
import shutil
import sys
import tempfile
import time
import zlib
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import shared_memory

import h5py
import numpy as np
import zarr

from .. import events
from .. import parallel
from ..config import available_cpus

logger = logging.getLogger("spimprep")

IMS_CHUNKS = (32, 128, 128)
GZIP_LEVEL = 2

DEFAULT_COLORS = [
    (1.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, 0.0, 1.0),
    (1.0, 0.0, 1.0),
    (0.0, 1.0, 1.0),
    (1.0, 1.0, 0.0),
    (1.0, 1.0, 1.0),
]

_UNIT_TO_UM = {
    "micrometer": 1.0,
    "um": 1.0,
    "nanometer": 1e-3,
    "nm": 1e-3,
    "millimeter": 1e3,
    "mm": 1e3,
    None: 1.0,
}


# ---------------------------------------------------------------------------
# pyramid / histogram rules
# ---------------------------------------------------------------------------


def pyramid_shapes(shape_zyx, voxel_size_zyx, chunks=IMS_CHUNKS):
    """Sizes (z, y, x) of each resolution level, and which dims were halved
    to get from level r-1 to level r (False for level 0)."""
    shapes = [tuple(int(s) for s in shape_zyx)]
    halved = [(False, False, False)]
    vs = [float(v) for v in voxel_size_zyx]
    # math.prod on Python ints: np.prod counts in int32 on Windows with
    # numpy < 2, which wraps for volumes over 2**31 voxels (no pyramid)
    chunk_vol = math.prod(int(c) for c in chunks)
    while math.prod(shapes[-1]) > chunk_vol:
        cur = shapes[-1]
        min_vs = min(v for v, n in zip(vs, cur) if n > 1)
        h = tuple(n > 1 and v < 2 * min_vs for v, n in zip(vs, cur))
        if not any(h):
            break
        shapes.append(tuple(n // 2 if hd else n for n, hd in zip(cur, h)))
        halved.append(h)
        vs = [v * 2 if hd else v for v, hd in zip(vs, h)]
    return shapes, halved


def padded_shape(shape, chunks=IMS_CHUNKS):
    return tuple(int(math.ceil(n / c) * c) for n, c in zip(shape, chunks))


def binned_histogram(full_hist, nbins):
    """Imaris histogram over [0, max]: bin = value * nbins // (max + 1)."""
    nz = np.flatnonzero(full_hist)
    vmax = int(nz[-1]) if nz.size else 0
    values = np.arange(vmax + 1, dtype=np.int64)
    idx = values * nbins // (vmax + 1)
    return (
        np.bincount(idx, weights=full_hist[: vmax + 1], minlength=nbins).astype(
            np.uint64
        )[:nbins],
        vmax,
    )


def downsample(planes, halve, out_yx):
    """2x mean along the halved dims, truncated (matches ImarisConvert).
    planes: (n, Y, X) uint16; if halve[0], n must be even."""
    hz, hy, hx = halve
    oy, ox = out_yx
    a = planes.astype(np.uint32)
    if hz:
        a = a[0::2] + a[1::2]
    if hy:
        a = a[:, : 2 * oy : 2] + a[:, 1 : 2 * oy : 2]
    if hx:
        a = a[:, :, : 2 * ox : 2] + a[:, :, 1 : 2 * ox : 2]
    a //= 1 << (int(hz) + int(hy) + int(hx))
    return a.astype(planes.dtype)


def _compress_chunk(block):
    return zlib.compress(np.ascontiguousarray(block).data, GZIP_LEVEL)


def _iter_chunks(block, z_off, padded_yx, chunks=IMS_CHUNKS):
    """Yield (offset, padded chunk) for a (<=cz, Y, X) block whose first plane
    is at z_off. Pads to whole chunks with zeros."""
    cz, cy, cx = chunks
    nz, ny, nx = block.shape
    py, px = padded_yx
    for y0 in range(0, py, cy):
        for x0 in range(0, px, cx):
            sub = block[:, y0 : y0 + cy, x0 : x0 + cx]
            if sub.shape != (cz, cy, cx):
                buf = np.zeros((cz, cy, cx), dtype=block.dtype)
                buf[: sub.shape[0], : sub.shape[1], : sub.shape[2]] = sub
                sub = buf
            yield (z_off, y0, x0), sub


# ---------------------------------------------------------------------------
# full-resolution workers (processes)
# ---------------------------------------------------------------------------

_W = {}
# with the fork start method, workers inherit this anonymous shared mapping
# (nothing named in /dev/shm that systemd-logind RemoveIPC could delete when
# the user's last login session on the node ends)
_FORK_BUF = {}


class _SlabBuffer:
    """Shared slab buffer: anonymous shared mmap for fork, named
    multiprocessing.shared_memory otherwise (spawn / forkserver / Windows)."""

    def __init__(self, nbytes, start_method):
        self.name = None
        if start_method == "fork":
            self.buf = mmap.mmap(-1, nbytes)
            self.shm = None
        else:
            self.shm = shared_memory.SharedMemory(create=True, size=nbytes)
            self.buf = self.shm.buf
            self.name = self.shm.name

    def close(self):
        if self.shm is not None:
            self.shm.close()
            try:
                self.shm.unlink()
            except FileNotFoundError:  # already removed (e.g. RemoveIPC)
                pass
        else:
            try:
                self.buf.close()
            except BufferError:  # numpy views still alive; freed with them
                pass


def _attach_shared_memory(name):
    """Attach to the parent's shared memory; only the parent (its owner)
    unlinks it. Workers started by multiprocessing share the parent's resource
    tracker, so attaching (which registers the segment again before Python
    3.13) does not make it look leaked; 3.13+ can skip the tracking."""
    if sys.version_info >= (3, 13):
        return shared_memory.SharedMemory(name=name, track=False)
    return shared_memory.SharedMemory(name=name)


def _worker_init(zarr_path, array_path, prefix, shm_name, slab_shape, dtype):
    _W["arr"] = zarr.open_array(os.path.join(zarr_path, array_path), mode="r")
    _W["prefix"] = prefix
    if shm_name is None:
        buf = _FORK_BUF["buf"]
    else:
        shm = _attach_shared_memory(shm_name)
        _W["shm"] = shm  # keep a reference
        buf = shm.buf
    _W["slab"] = np.ndarray(slab_shape, dtype=dtype, buffer=buf)


def _worker_tile(c, z0, nz_valid, y0, y1, x0, x1, padded_yx):
    """Read one (slab x tile) region of channel c into shared memory, return
    its histogram and its gzip-compressed Imaris chunks."""
    arr = _W["arr"]
    slab = _W["slab"]
    ny = min(y1, arr.shape[-2]) - y0
    nx = min(x1, arr.shape[-1]) - x0
    data = arr[
        _W["prefix"]
        + (c, slice(z0, z0 + nz_valid), slice(y0, y0 + ny), slice(x0, x0 + nx))
    ]
    slab[:nz_valid, y0 : y0 + ny, x0 : x0 + nx] = data
    hist = np.bincount(
        data.ravel(), minlength=65536 if data.dtype.itemsize == 2 else 256
    )

    cz, cy, cx = IMS_CHUNKS
    py, px = padded_yx
    tile_y1, tile_x1 = min(y1, py), min(x1, px)
    out = []
    nz_pad = int(math.ceil(nz_valid / cz) * cz)
    for zz in range(0, nz_pad, cz):
        for yy in range(y0, tile_y1, cy):
            for xx in range(x0, tile_x1, cx):
                block = np.zeros(IMS_CHUNKS, dtype=data.dtype)
                sub = data[zz : zz + cz, yy - y0 : yy - y0 + cy, xx - x0 : xx - x0 + cx]
                block[: sub.shape[0], : sub.shape[1], : sub.shape[2]] = sub
                out.append(((z0 + zz, yy, xx), _compress_chunk(block)))
    return hist, out


# ---------------------------------------------------------------------------
# lower resolution levels (main process, threads)
# ---------------------------------------------------------------------------


class _Level:
    """Accumulates z-planes of one resolution level, writes whole chunk rows,
    and forwards downsampled planes to the next level."""

    def __init__(self, dset, shape, halve_next, next_level, pool):
        self.dset = dset
        self.shape = shape
        self.padded = dset.shape
        self.halve_next = halve_next  # halve flags to go to next level
        self.next = next_level
        self.pool = pool
        self.z_written = 0
        self.pending = None  # planes not yet written (< cz)
        self.carry = None  # odd plane waiting for a partner (for downsampling)
        self.hist = np.zeros(65536, dtype=np.int64)

    def add(self, planes):
        # never keep more planes than the level has (floor of odd sizes)
        remaining = (
            self.shape[0]
            - self.z_written
            - (0 if self.pending is None else len(self.pending))
        )
        planes = planes[: max(remaining, 0)]
        if len(planes) == 0:
            return
        self.hist += _threaded_hist(planes, self.pool)
        self._forward(planes)
        self.pending = (
            planes if self.pending is None else np.concatenate([self.pending, planes])
        )
        cz = IMS_CHUNKS[0]
        n_full = (len(self.pending) // cz) * cz
        if n_full:
            self._write(self.pending[:n_full])
            self.pending = self.pending[n_full:]

    def _forward(self, planes):
        if self.next is None:
            return
        if self.carry is not None:
            planes = np.concatenate([self.carry, planes])
            self.carry = None
        if self.halve_next[0]:
            if len(planes) % 2:
                self.carry = planes[-1:].copy()
                planes = planes[:-1]
            if len(planes) == 0:
                return
        out = _threaded_downsample(
            planes, self.halve_next, self.next.shape[1:], self.pool
        )
        self.next.add(out)

    def _write(self, block):
        z0 = self.z_written
        cz = IMS_CHUNKS[0]
        for zs in range(0, len(block), cz):
            sub = block[zs : zs + cz]
            items = list(_iter_chunks(sub, z0 + zs, self.padded[1:]))
            comp = self.pool.map(lambda it: (it[0], _compress_chunk(it[1])), items)
            for off, data in comp:
                self.dset.id.write_direct_chunk(off, data)
        self.z_written += len(block)

    def finish(self):
        if self.pending is not None and len(self.pending):
            self._write(self.pending)
            self.pending = None
        # zero chunks for padding rows never written (z beyond data)
        if self.next is not None:
            self.next.finish()


def _threaded_hist(planes, pool):
    parts = pool.map(lambda p: np.bincount(p.ravel(), minlength=65536), planes)
    return np.sum(list(parts), axis=0)


def _threaded_downsample(planes, halve, out_yx, pool):
    step = 2 if halve[0] else 1
    idx = range(0, len(planes) - step + 1, step)
    parts = list(
        pool.map(lambda i: downsample(planes[i : i + step], halve, out_yx), idx)
    )
    return np.concatenate(parts)


# ---------------------------------------------------------------------------
# metadata
# ---------------------------------------------------------------------------


def _attr(s):
    return np.frombuffer(str(s).encode(), dtype="S1")


def _set_attrs(obj, d):
    for k, v in d.items():
        obj.attrs[k] = _attr(v)


def _color_range(full_hist, lo_pct=0.1, hi_pct=99.99):
    cum = np.cumsum(full_hist)
    if cum[-1] == 0:
        return 0.0, 1.0
    lo = int(np.searchsorted(cum, cum[-1] * lo_pct / 100))
    hi = int(np.searchsorted(cum, cum[-1] * hi_pct / 100))
    return float(lo), float(max(hi, lo + 1))


def _hex_to_rgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i : i + 2], 16) / 255 for i in (0, 2, 4))


def read_ome_zarr_meta(zarr_path, level=0):
    """Return (array path, index prefix for non-czyx axes, n_channels,
    shape_zyx, voxel_size_zyx in um, channel names from omero or None)."""
    grp = zarr.open_group(zarr_path, mode="r")
    attrs = dict(grp.attrs)
    if "ome" in attrs:  # NGFF 0.5
        attrs = attrs["ome"]
    ms = attrs["multiscales"][0]
    axes = [a["name"] if isinstance(a, dict) else a for a in ms["axes"]]
    units = {(a["name"]): a.get("unit") for a in ms["axes"] if isinstance(a, dict)}
    ds = ms["datasets"][level]
    scale = next(
        t["scale"] for t in ds["coordinateTransformations"] if t["type"] == "scale"
    )
    arr = grp[ds["path"]]
    prefix = []
    for ax in axes:
        if ax in ("c", "z", "y", "x"):
            continue
        prefix.append(0)  # e.g. t
    if "c" not in axes:
        raise ValueError("OME-Zarr without a channel axis is not supported")
    shape = dict(zip(axes, arr.shape))
    sc = dict(zip(axes, scale))
    voxel = tuple(float(sc[a]) * _UNIT_TO_UM.get(units.get(a), 1.0) for a in "zyx")
    names = None
    if "omero" in attrs and "channels" in attrs["omero"]:
        names = [ch.get("label") for ch in attrs["omero"]["channels"]]
    return (
        ds["path"],
        tuple(prefix),
        int(shape["c"]),
        (int(shape["z"]), int(shape["y"]), int(shape["x"])),
        voxel,
        names,
        arr.dtype,
        arr.chunks,
    )


# ---------------------------------------------------------------------------
# main entry point
# ---------------------------------------------------------------------------


def zarr_to_ims(
    zarr_path,
    ims_path,
    channel_names=None,
    channel_colors=None,
    level=0,
    n_workers=None,
    n_threads=None,
    slab_z=None,
    staging_dir=None,
    image_name=None,
    start_method=None,
    log=None,
    provenance=None,
):
    """Convert an OME-Zarr (axes [t,]c,z,y,x, uint16) to an Imaris .ims file.

    channel_colors: list of hex strings ('FF0000') or RGB tuples in [0, 1].
    staging_dir: write here first, then copy to ims_path (use local disk).
    slab_z: z-planes read per pass (multiple of 64); default: the zarr chunk z
        size (rounded up to 64). Memory ~ slab_z * Y * X * 2 bytes.
    start_method: multiprocessing start method (default: spimprep's, i.e. fork
        on Linux and spawn on macOS / Windows).
    log: function taking a message (default: the "spimprep" logger).
    provenance: dict stored as JSON in the SPIMprep/provenance dataset, with
        a short summary in DataSetInfo/SPIMprep (see spimprep_core.provenance).
    """
    if log is None:
        log = logger.info

    t_start = time.time()
    arr_path, prefix, n_chan, shape, voxel, omero_names, dtype, zchunks = (
        read_ome_zarr_meta(zarr_path, level)
    )
    if np.dtype(dtype) != np.uint16:
        raise ValueError(f"only uint16 is supported, got {dtype}")
    n_workers = n_workers or available_cpus()
    n_threads = n_threads or available_cpus()
    names = list(
        channel_names or omero_names or [f"Channel {c}" for c in range(n_chan)]
    )
    colors = [
        _hex_to_rgb(col) if isinstance(col, str) else tuple(col)
        for col in (channel_colors or [])
    ]
    for i in range(len(colors), n_chan):
        colors.append(DEFAULT_COLORS[i] if i < len(DEFAULT_COLORS) else (1.0, 1.0, 1.0))

    shapes, halved = pyramid_shapes(shape, voxel)
    log(f"input {zarr_path} level {level}: c={n_chan} zyx={shape} voxel(um)={voxel}")
    log(f"{len(shapes)} resolution levels: {shapes}")

    cz, cy, cx = IMS_CHUNKS
    if slab_z is None:
        slab_z = zchunks[-3]
    slab_z = max(64, int(math.ceil(slab_z / 64) * 64))
    tile_y = max(cy, int(math.ceil(zchunks[-2] / cy) * cy))
    tile_x = max(cx, int(math.ceil(zchunks[-1] / cx) * cx))

    out_final = os.fspath(ims_path)
    if staging_dir:
        os.makedirs(staging_dir, exist_ok=True)
        fd, out_tmp = tempfile.mkstemp(suffix=".ims", dir=staging_dir)
        os.close(fd)
    else:
        out_tmp = out_final + ".partial"

    padded0 = padded_shape(shape)
    slab_shape = (slab_z, padded0[1], padded0[2])
    method = parallel.mp_context(start_method).get_start_method()
    shm = _SlabBuffer(math.prod(int(n) for n in slab_shape) * 2, method)
    _FORK_BUF["buf"] = shm.buf
    slab = np.ndarray(slab_shape, dtype=np.uint16, buffer=shm.buf)
    hists = np.zeros((n_chan, len(shapes), 65536), dtype=np.int64)

    try:
        with h5py.File(
            out_tmp, "w", libver="earliest", locking=False
        ) as f, parallel.pool(
            n_workers,
            _worker_init,
            (
                os.fspath(zarr_path),
                arr_path,
                prefix,
                shm.name,
                slab_shape,
                np.uint16,
            ),
            start_method=method,
        ) as procs, ThreadPoolExecutor(
            n_threads
        ) as threads:
            _write_root_attrs(f)
            dsets = {}
            for r, s in enumerate(shapes):
                for c in range(n_chan):
                    g = f.require_group(
                        f"DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}"
                    )
                    dsets[r, c] = g.create_dataset(
                        "Data",
                        shape=padded_shape(s),
                        dtype=np.uint16,
                        chunks=IMS_CHUNKS,
                        compression="gzip",
                        compression_opts=GZIP_LEVEL,
                        shuffle=False,
                        fillvalue=0,
                    )

            # progress events: z slabs over all channels
            n_slabs = -(-shape[0] // slab_z) if shape[0] else 0
            events.progress(0, n_chan * n_slabs, "slabs")
            for c in range(n_chan):
                t_c = time.time()
                levels = [None] * len(shapes)
                for r in range(len(shapes) - 1, 0, -1):
                    nxt = levels[r + 1] if r + 1 < len(shapes) else None
                    h_next = halved[r + 1] if r + 1 < len(shapes) else None
                    levels[r] = _Level(dsets[r, c], shapes[r], h_next, nxt, threads)
                carry = None
                for z0 in range(0, padded0[0], slab_z):
                    nz_valid = max(0, min(slab_z, shape[0] - z0))
                    nz_slab = min(slab_z, padded0[0] - z0)
                    if nz_valid == 0:
                        break  # padding only; chunks stay unallocated (fill value 0)
                    futs = [
                        procs.submit(
                            _worker_tile,
                            c,
                            z0,
                            nz_valid,
                            y0,
                            y0 + tile_y,
                            x0,
                            x0 + tile_x,
                            padded0[1:],
                        )
                        for y0 in range(0, padded0[1], tile_y)
                        for x0 in range(0, padded0[2], tile_x)
                    ]
                    for fut in futs:
                        h, chunks = fut.result()
                        hists[c, 0, : len(h)] += h
                        for off, data in chunks:
                            dsets[0, c].id.write_direct_chunk(off, data)
                    # slab regions outside the data (y/x padding) are not
                    # touched by the workers; they are never read below
                    planes = slab[:nz_valid, : shape[1], : shape[2]]
                    if len(shapes) > 1:
                        if carry is not None:
                            planes = np.concatenate([carry, planes])
                            carry = None
                        if halved[1][0] and len(planes) % 2:
                            carry = planes[-1:].copy()
                            planes = planes[:-1]
                        if len(planes):
                            levels[1].add(
                                _threaded_downsample(
                                    planes, halved[1], shapes[1][1:], threads
                                )
                            )
                    log(
                        f"  channel {c}: z {z0 + nz_valid}/{shape[0]} "
                        f"({time.time() - t_c:.0f}s)"
                    )
                    events.progress(
                        c * n_slabs + z0 // slab_z + 1, n_chan * n_slabs, "slabs"
                    )
                if len(shapes) > 1:
                    levels[1].finish()
                    for r in range(1, len(shapes)):
                        hists[c, r] = levels[r].hist
                log(f"  channel {c} done in {time.time() - t_c:.0f}s")

            for c in range(n_chan):
                for r in range(len(shapes)):
                    g = f[f"DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}"]
                    h256, vmax = binned_histogram(hists[c, r], 256)
                    h1024, _ = binned_histogram(hists[c, r], 1024)
                    g.create_dataset("Histogram", data=h256)
                    g.create_dataset("Histogram1024", data=h1024)
                    z, y, x = shapes[r]
                    _set_attrs(
                        g,
                        {
                            "HistogramMin": "0.000",
                            "HistogramMax": f"{vmax:.3f}",
                            "HistogramMin1024": "0.000",
                            "HistogramMax1024": f"{vmax:.3f}",
                            "ImageSizeX": x,
                            "ImageSizeY": y,
                            "ImageSizeZ": z,
                        },
                    )
            ranges = [_color_range(hists[c, 0]) for c in range(n_chan)]
            _write_dataset_info(
                f,
                shape,
                voxel,
                names,
                colors,
                ranges,
                image_name or _default_image_name(out_final),
            )
            _write_thumbnail(f, shapes, n_chan, colors, ranges)
            if provenance is not None:
                _write_provenance(f, provenance)
    finally:
        del slab
        _FORK_BUF.clear()
        shm.close()

    t_write = time.time() - t_start
    size = os.path.getsize(out_tmp)
    log(
        f"wrote {size / 1e9:.1f} GB in {t_write:.0f}s ({size / 1e9 / max(t_write, 1e-9):.2f} GB/s)"
    )
    if out_tmp != out_final:
        t0 = time.time()
        os.makedirs(os.path.dirname(os.path.abspath(out_final)), exist_ok=True)
        if staging_dir:
            shutil.copyfile(out_tmp, out_final + ".partial")
            os.replace(out_final + ".partial", out_final)
            os.remove(out_tmp)
            log(f"copied to {out_final} in {time.time() - t0:.0f}s")
        else:
            os.replace(out_tmp, out_final)
    return out_final


def _write_root_attrs(f):
    _set_attrs(
        f,
        {
            "DataSetDirectoryName": "DataSet",
            "DataSetInfoDirectoryName": "DataSetInfo",
            "ImarisDataSet": "ImarisDataSet",
            "ImarisVersion": "5.5.0",
            "ThumbnailDirectoryName": "Thumbnail",
        },
    )
    f.attrs["NumberOfDataSets"] = np.array([1], dtype=np.uint32)


def _write_dataset_info(f, shape, voxel, names, colors, ranges, image_name):
    z, y, x = shape
    vz, vy, vx = voxel
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    info = f.require_group("DataSetInfo")
    _set_attrs(
        info.require_group("Image"),
        {
            "Description": "(description not specified)",
            "ExtMin0": f"{0:.9f}",
            "ExtMin1": f"{0:.9f}",
            "ExtMin2": f"{0:.9f}",
            "ExtMax0": f"{x * vx:.9f}",
            "ExtMax1": f"{y * vy:.9f}",
            "ExtMax2": f"{z * vz:.9f}",
            "Name": image_name,
            "RecordingDate": now,
            "ResampleDimensionX": "true",
            "ResampleDimensionY": "true",
            "ResampleDimensionZ": "true",
            "Unit": "um",
            "X": x,
            "Y": y,
            "Z": z,
        },
    )
    _set_attrs(info.require_group("Imaris"), {"Version": "11.0.0"})
    _set_attrs(
        info.require_group("ImarisDataSet"),
        {"Creator": "SPIMprep", "NumberOfImages": "1", "Version": "11.0.0"},
    )
    _set_attrs(info.require_group("Log"), {"Entries": "0"})
    _set_attrs(
        info.require_group("TimeInfo"),
        {"DatasetTimePoints": "1", "FileTimePoints": "1", "TimePoint1": now},
    )
    for c, (name, col, (lo, hi)) in enumerate(zip(names, colors, ranges)):
        _set_attrs(
            info.require_group(f"Channel {c}"),
            {
                "AcquisitionMode": "unknown",
                "Color": " ".join(f"{v:.3f}" for v in col),
                "ColorMode": "BaseColor",
                "ColorOpacity": "1.000",
                "ColorRange": f"{lo:.3f} {hi:.3f}",
                "Description": "(description not specified)",
                "GammaCorrection": "1.000",
                "Name": name,
                "SamplesPerPixel": "1",
            },
        )


def _write_provenance(f, record):
    """Version and summary as DataSetInfo/SPIMprep attributes (shown by Imaris
    with the image properties); the full record as JSON in SPIMprep/provenance.
    """
    from .. import provenance as prov

    _set_attrs(f.require_group("DataSetInfo/SPIMprep"), prov.summary(record))
    text = json.dumps(record, indent=1, default=str).encode()
    # a fixed-length string scalar, readable in HDFView / h5dump
    f.require_group("SPIMprep").create_dataset("provenance", data=np.bytes_(text))


def read_provenance(ims_path) -> dict | None:
    """The provenance record written with an .ims file (None if absent)."""
    with h5py.File(ims_path, "r", locking=False) as f:
        if "SPIMprep/provenance" not in f:
            return None
        return json.loads(f["SPIMprep/provenance"][()].decode())


def _write_thumbnail(f, shapes, n_chan, colors, ranges, size=256):
    """RGBA maximum intensity projection (along z), longest side = size,
    stored as (H, W*4) uint8 like ImarisConvert."""
    r = len(shapes) - 1
    while r > 0 and max(shapes[r][1:]) < size:
        r -= 1
    z, y, x = shapes[r]
    scale = size / max(y, x)
    h, w = max(1, round(y * scale)), max(1, round(x * scale))
    yi = np.minimum((np.arange(h) / scale).astype(int), y - 1)
    xi = np.minimum((np.arange(w) / scale).astype(int), x - 1)
    rgb = np.zeros((h, w, 3), dtype=np.float32)
    for c in range(n_chan):
        d = f[f"DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}/Data"][:z, :y, :x]
        mip = d.max(axis=0)[np.ix_(yi, xi)].astype(np.float32)
        lo, hi = ranges[c]
        mip = np.clip((mip - lo) / max(hi - lo, 1), 0, 1)
        rgb += mip[..., None] * np.asarray(colors[c], dtype=np.float32)
    rgba = np.empty((h, w, 4), dtype=np.uint8)
    rgba[..., :3] = (np.clip(rgb, 0, 1) * 255).astype(np.uint8)
    rgba[..., 3] = 255
    f.require_group("Thumbnail").create_dataset("Data", data=rgba.reshape(h, w * 4))


def _default_image_name(path):
    name = os.path.basename(path)
    return name[: -len(".ims")] if name.lower().endswith(".ims") else name
