"""Fast reader for UltraMicroscope Blaze (ImSpector) OME-TIFF z-stacks.

Each Blaze ``*_Cxx.ome.tif`` file is a single-channel z-stack written as an
uncompressed, strip-based TIFF in which every page (z-plane) is stored as a
contiguous block followed by its IFD, at a constant stride.  Opening these files
with ``tifffile`` (``TiffFile.series`` / ``imread(aszarr=True)``) walks the whole
IFD chain (one small random read per z-plane) and, because the OME-XML links
the channel files into a single multi-file CZYX series, it does this for *all*
channel files.  Over NFS that costs ~50 s per file (~150 s per tile), and it is
paid serially while the dask graph is being built.

Here we read only the first two IFDs, infer the page stride, spot-check the
inferred layout against a few IFDs (including the last), and then read slabs of
z-planes with a single large sequential ``pread`` per slab.  This is ~1000x
faster to open, and slab reads stream at the full NFS bandwidth so they can be
parallelised across files/slabs. Reads use ``os.preadv`` where available and
seek + readinto on Windows, on handles kept open per thread (``KEEP_OPEN``).

If the layout is not regular (compressed, non-contiguous, variable stride),
``BlazeTiff`` transparently falls back to tifffile page reads.
"""

from __future__ import annotations

import os
import re
import threading
import time
from collections import OrderedDict

import numpy as np
import tifffile

from .. import readstats

_PREADV = hasattr(os, "preadv")


# Open file handles kept per thread (LRU), so a stack read slab by slab is
# opened once rather than once per slab: opening costs a round trip on network
# shares (more on SMB than NFS). 0 opens and closes the file for every read.
KEEP_OPEN = 16

_TLS = threading.local()


def _handles() -> OrderedDict:
    h = getattr(_TLS, "handles", None)
    if h is None:
        h = _TLS.handles = OrderedDict()
    return h


def _open(path: str):
    """A handle of path: an fd (os.preadv platforms) or an unbuffered file."""
    t0 = time.perf_counter()
    fh = os.open(path, os.O_RDONLY) if _PREADV else open(path, "rb", buffering=0)
    readstats.add("tiff_open", 0, time.perf_counter() - t0)
    return fh


def _close(fh) -> None:
    if isinstance(fh, int):
        os.close(fh)
    else:
        fh.close()


def _fill(fh, offset: int, mv: memoryview, path: str) -> None:
    nbytes = len(mv)
    pos = 0
    if isinstance(fh, int):
        while pos < nbytes:
            got = os.preadv(fh, [mv[pos:]], offset + pos)
            if got <= 0:
                raise IOError(f"short read from {path}")
            pos += got
        return
    fh.seek(offset)
    while pos < nbytes:
        got = fh.readinto(mv[pos:])
        if not got:
            raise IOError(f"short read from {path}")
        pos += got


def _read_exact(path: str, offset: int, mv: memoryview) -> None:
    """Fill mv with bytes of path from offset: os.preadv where available (Linux,
    macOS; no seek), else seek + readinto (Windows). Handles are kept open per
    thread (KEEP_OPEN most recent files), so no locking is needed."""
    t0 = time.perf_counter()
    if KEEP_OPEN <= 0:
        fh = _open(path)
        try:
            _fill(fh, offset, mv, path)
        finally:
            _close(fh)
    else:
        handles = _handles()
        fh = handles.get(path)
        if fh is None:
            fh = handles[path] = _open(path)
            while len(handles) > KEEP_OPEN:
                _close(handles.popitem(last=False)[1])
        else:
            handles.move_to_end(path)
        try:
            _fill(fh, offset, mv, path)
        except OSError:
            # e.g. a stale handle: drop it and retry once with a fresh one
            handles.pop(path, None)
            _close(fh)
            fh = handles[path] = _open(path)
            _fill(fh, offset, mv, path)
    readstats.add("tiff_read", len(mv), time.perf_counter() - t0)


def close_handles() -> None:
    """Close this thread's kept handles."""
    handles = _handles()
    while handles:
        _close(handles.popitem()[1])


def _ome_size_z(description: str | None) -> int | None:
    if not description:
        return None
    m = re.search(r'SizeZ="(\d+)"', description)
    return int(m.group(1)) if m else None


class BlazeTiff:
    """Lazy, thread-safe reader of a single-channel ZYX OME-TIFF stack."""

    def __init__(self, path: str, validate: bool = True):
        self.path = str(path)
        with tifffile.TiffFile(self.path, _multifile=False) as tf:
            p0 = tf.pages.first
            self.dtype = np.dtype(p0.dtype)
            self.plane_shape = tuple(int(s) for s in p0.shape)
            self.plane_nbytes = int(np.prod(self.plane_shape)) * self.dtype.itemsize

            nz = _ome_size_z(p0.description)
            if nz is None:
                # no OME SizeZ - fall back to walking the IFDs (slow but correct)
                nz = len(tf.pages)
            self.nz = nz
            self.shape = (self.nz,) + self.plane_shape

            regular = (
                p0.compression == 1
                and p0.is_contiguous
                and p0.fillorder == 1
                and p0.predictor == 1
                and tf.byteorder == "<"
                and self.nz > 1
            )
            if regular:
                self.offset0 = int(p0.dataoffsets[0])
                p1 = tf.pages[1]
                self.stride = int(p1.dataoffsets[0]) - self.offset0
                # IFD position relative to its page data (page 0's IFD may live
                # elsewhere, e.g. at the end of the file, so use page 1)
                self.ifd_delta = int(p1.offset) - int(p1.dataoffsets[0])
                regular = (
                    p1.is_contiguous
                    and self.stride >= self.plane_nbytes
                    and self.stride % self.dtype.itemsize == 0
                )
            if regular and validate:
                regular = self._validate_layout(tf)
            self.fast = bool(regular)
        self._fh = None

    # ------------------------------------------------------------------
    def _predicted_offset(self, z: int) -> int:
        return self.offset0 + z * self.stride

    def _validate_layout(self, tf: tifffile.TiffFile) -> bool:
        """Parse the IFDs of a few pages at their predicted locations
        (including the last page) and check their data offsets match."""
        fsize = os.path.getsize(self.path)
        if self._predicted_offset(self.nz - 1) + self.plane_nbytes > fsize:
            return False
        fh = tf.filehandle
        for z in sorted({1, self.nz // 3, (2 * self.nz) // 3, self.nz - 1} - {0}):
            ifd_off = self._predicted_offset(z) + self.ifd_delta
            try:
                fh.seek(ifd_off)
                page = tifffile.TiffPage(tf, index=z)
            except Exception:
                return False
            if (
                int(page.dataoffsets[0]) != self._predicted_offset(z)
                or tuple(page.shape) != self.plane_shape
                or not page.is_contiguous
            ):
                return False
        return True

    # ------------------------------------------------------------------
    def read(self, z0: int = 0, z1: int | None = None) -> np.ndarray:
        """Read planes [z0, z1) as a (z, y, x) numpy array."""
        z1 = self.nz if z1 is None else min(z1, self.nz)
        n = z1 - z0
        if n <= 0:
            return np.empty((0,) + self.plane_shape, self.dtype)
        if not self.fast:
            with tifffile.TiffFile(self.path, _multifile=False) as tf:
                return np.stack([tf.pages[z].asarray() for z in range(z0, z1)])

        # one sequential read covering all planes (and the IFDs in between)
        nbytes = (n - 1) * self.stride + self.plane_nbytes
        buf = np.empty(n * self.stride // self.dtype.itemsize, dtype=self.dtype)
        mv = memoryview(buf).cast("B")[:nbytes]
        _read_exact(self.path, self._predicted_offset(z0), mv)
        planes = buf.reshape(n, self.stride // self.dtype.itemsize)
        planes = planes[:, : self.plane_nbytes // self.dtype.itemsize]
        return planes.reshape((n,) + self.plane_shape)

    def record(self) -> dict:
        """What from_record needs to read this stack again without parsing its
        header: path, shape, dtype and, on the fast path, the page layout."""
        rec = {"path": self.path, "shape": list(self.shape), "dtype": self.dtype.str}
        rec["fast"] = bool(self.fast)
        if self.fast:
            rec.update(offset0=int(self.offset0), stride=int(self.stride))
        return rec

    @classmethod
    def from_record(cls, rec: dict) -> "BlazeTiff":
        """A reader from record() (no file access)."""
        self = cls.__new__(cls)
        self.path = str(rec["path"])
        self.shape = tuple(int(n) for n in rec["shape"])
        self.nz, self.plane_shape = self.shape[0], self.shape[1:]
        self.dtype = np.dtype(rec["dtype"])
        self.plane_nbytes = int(np.prod(self.plane_shape)) * self.dtype.itemsize
        self.fast = bool(rec.get("fast"))
        if self.fast:
            self.offset0, self.stride = int(rec["offset0"]), int(rec["stride"])
        self._fh = None
        return self

    def read_rows(self, z0: int, z1: int, z_step: int, y0: int, y1: int):
        """Planes z0, z0 + z_step, ... < z1, rows [y0, y1) (all columns), as a
        (z, y, x) array: one read per plane (its rows are contiguous), or one
        read of the whole run of planes when that reads less than twice the
        bytes needed."""
        zs = range(z0, min(z1, self.nz), z_step)
        ny, nx = self.plane_shape
        y0, y1 = max(0, y0), min(ny, y1)
        out = np.empty((len(zs), max(0, y1 - y0), nx), self.dtype)
        if not len(zs) or y1 <= y0:
            return out
        if not self.fast:
            with tifffile.TiffFile(self.path, _multifile=False) as tf:
                for k, z in enumerate(zs):
                    out[k] = tf.pages[z].asarray()[y0:y1]
            return out
        row = nx * self.dtype.itemsize
        need = len(zs) * (y1 - y0) * row
        span = (zs[-1] - zs[0]) * self.stride + (y1 - y0) * row
        if z_step == 1 and span < 2 * need:
            # rows y0 of the first plane to y1 of the last, in one read
            n = len(zs)
            nbytes = (n - 1) * self.stride + (y1 - y0) * row
            buf = np.empty(-(-(n * self.stride) // self.dtype.itemsize), self.dtype)
            mv = memoryview(buf).cast("B")[:nbytes]
            _read_exact(self.path, self._predicted_offset(zs[0]) + y0 * row, mv)
            items = self.stride // self.dtype.itemsize
            planes = buf[: n * items].reshape(n, items)[:, : (y1 - y0) * nx]
            out[:] = planes.reshape(n, y1 - y0, nx)
            return out
        for k, z in enumerate(zs):
            mv = memoryview(out[k]).cast("B")
            _read_exact(self.path, self._predicted_offset(z) + y0 * row, mv)
        return out

    def __getitem__(self, z):
        if isinstance(z, slice):
            z0, z1, step = z.indices(self.nz)
            return self.read(z0, z1)[::step]
        return self.read(int(z), int(z) + 1)[0]

    def to_dask(self, z_chunk: int = 64):
        """Lazy dask array (z, y, x) with z-slab chunks."""
        import dask.array as da

        chunks = (
            tuple(min(z_chunk, self.nz - z) for z in range(0, self.nz, z_chunk)),
        ) + tuple((s,) for s in self.plane_shape)

        def _load(block_info=None):
            (z0, z1), _, _ = block_info[None]["array-location"]
            return self.read(z0, z1)

        return da.map_blocks(
            _load, chunks=chunks, dtype=self.dtype, meta=np.array((), self.dtype)
        )
