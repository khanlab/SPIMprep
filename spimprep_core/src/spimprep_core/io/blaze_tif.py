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
seek + readinto on Windows.

If the layout is not regular (compressed, non-contiguous, variable stride),
``BlazeTiff`` transparently falls back to tifffile page reads.
"""

from __future__ import annotations

import os
import re

import numpy as np
import tifffile


def _read_exact(path: str, offset: int, mv: memoryview) -> None:
    """Fill mv with bytes of path from offset: os.preadv where available (Linux,
    macOS; no seek, thread-safe), else seek + readinto (Windows)."""
    nbytes = len(mv)
    pos = 0
    if hasattr(os, "preadv"):
        fd = os.open(path, os.O_RDONLY)
        try:
            while pos < nbytes:
                got = os.preadv(fd, [mv[pos:]], offset + pos)
                if got <= 0:
                    raise IOError(f"short read from {path}")
                pos += got
        finally:
            os.close(fd)
        return
    with open(path, "rb", buffering=0) as fh:
        fh.seek(offset)
        while pos < nbytes:
            got = fh.readinto(mv[pos:])
            if not got:
                raise IOError(f"short read from {path}")
            pos += got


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
