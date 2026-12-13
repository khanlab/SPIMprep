"""Reading the imported tiles, with the flatfield correction applied on read.

The flatfield step only fits the BaSiC profiles; every step that reads tiles
(channel scoring, gains, registration, fusion, QC) reads WORK/raw.zarr through
a TileSource, which applies

    corrected = clip((raw - darkfield) / flatfield, 0, 65535) -> uint16

per plane, in float32, exactly as the step that wrote flatcorr.zarr did (so the
values are identical). With flatfield.write_corrected the corrected copy is
written instead and read as is.

A TileSource is small and picklable (paths only); each process loads the
profiles once (see Correction.profiles).
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import readstats

log = logging.getLogger("spimprep")

_PROFILES: dict = {}  # per process: Correction.key -> (flats, darks)


def read_chunks(arr) -> tuple:
    """Chunk shape to read a zarr array in: its shards if sharded (whole shard
    files), else its chunks."""
    shards = getattr(arr, "shards", None)
    return tuple(int(c) for c in (shards or arr.chunks))


@dataclass(frozen=True)
class Correction:
    """Flatfield profiles of each channel (BaSiC model dirs), applied to tiles of
    shape_yx."""

    model_dirs: tuple
    shape_yx: tuple
    stamp: tuple = ()  # (size, mtime_ns) of each profiles.npz (cache key)

    @classmethod
    def from_model_dirs(cls, model_dirs, shape_yx) -> "Correction":
        dirs = tuple(str(d) for d in model_dirs)
        stamp = []
        for d in dirs:
            st = (Path(d) / "profiles.npz").stat()
            stamp.append((st.st_size, st.st_mtime_ns))
        return cls(dirs, tuple(int(n) for n in shape_yx), tuple(stamp))

    @property
    def key(self) -> tuple:
        return (self.model_dirs, self.shape_yx, self.stamp)

    def profiles(self) -> tuple:
        """(flats, darks), each (c, y, x) float32, loaded once per process.
        darks is None when every darkfield is zero (the default fit), which
        gives the same values without the subtraction."""
        p = _PROFILES.get(self.key)
        if p is None:
            from .steps.flatfield import load_profiles

            flats, darks = load_profiles(self.model_dirs, self.shape_yx)
            flats = np.stack(flats).astype(np.float32)
            darks = np.stack(darks).astype(np.float32)
            p = _PROFILES[self.key] = (flats, None if not darks.any() else darks)
        return p

    def apply(self, x, sel_c, sel_y, sel_x, factors=None) -> np.ndarray:
        """Correct x (c, z, y, x), read at channels sel_c and y/x sel_y, sel_x
        (slices) of the tile; then scale by the tile gains (factors, as
        TileSet.tile_scale, sliced to x) if given."""
        flats, darks = self.profiles()
        f = flats[sel_c, sel_y, sel_x][:, None]
        d = None if darks is None else darks[sel_c, sel_y, sel_x][:, None]
        return correct(x, f, d, factors)


def correct(x, flat, dark=None, factors=None) -> np.ndarray:
    """clip((x - dark) / flat) truncated to x's integer dtype, then, with
    factors, (that * factors) rounded half to even and clipped: in one float32
    buffer, the same values as writing the corrected tiles and scaling them
    with stitching.base._scale_block."""
    info = np.iinfo(x.dtype)
    y = x.astype(np.float32)
    if dark is not None:
        y -= dark
    y /= flat
    np.clip(y, info.min, info.max, out=y)
    if factors is None:
        return y.astype(x.dtype)
    np.trunc(y, out=y)
    y *= factors
    np.rint(y, out=y)
    np.clip(y, info.min, info.max, out=y)
    return y.astype(x.dtype)


def _as_slices(key, shape) -> tuple:
    """Index key (ints / slices, possibly short) -> (slices, int axes)."""
    if not isinstance(key, tuple):
        key = (key,)
    if any(k is Ellipsis for k in key):
        i = key.index(Ellipsis)
        key = key[:i] + (slice(None),) * (len(shape) - len(key) + 1) + key[i + 1 :]
    key = key + (slice(None),) * (len(shape) - len(key))
    out, ints = [], []
    for ax, (k, n) in enumerate(zip(key, shape)):
        if isinstance(k, slice):
            out.append(k)
        else:
            k = int(k) % n
            out.append(slice(k, k + 1))
            ints.append(ax)
    return tuple(out), tuple(ints)


class TileArray:
    """Array-like (tile, c, z, y, x) view of a tile zarr with the correction
    applied on read; supports integer and slice (also strided) indexing."""

    def __init__(self, source: "TileSource"):
        import zarr

        self.source = source
        self.arr = zarr.open_array(str(source.path), mode="r")
        self.shape = tuple(int(n) for n in self.arr.shape)
        self.dtype = self.arr.dtype
        self.ndim = len(self.shape)
        self.chunks = read_chunks(self.arr)

    def __getitem__(self, key):
        t0 = time.perf_counter()
        corr = self.source.correction
        sl, ints = _as_slices(key, self.shape)
        if corr is None:
            x = self.arr[key]
        else:
            x = self.arr[sl]
            if x.size:
                x = corr.apply(x, sl[1], sl[3], sl[4])
            if ints:
                x = x.reshape([n for ax, n in enumerate(x.shape) if ax not in ints])
        readstats.request(
            sl,
            self.shape,
            self.arr.chunks,
            self.dtype.itemsize,
            x.nbytes,
            time.perf_counter() - t0,
        )
        return x


@dataclass(frozen=True)
class TileSource:
    """Tile zarr (tile, c, z, y, x) plus the flatfield correction to apply on
    read (None: read as stored)."""

    path: str
    correction: Correction | None = None

    def open(self) -> TileArray:
        return TileArray(self)

    def exists(self) -> bool:
        return Path(self.path).exists()

    def dask(self):
        """The corrected tiles as a dask array, chunked like the zarr's shards."""
        import dask.array as da
        from dask.base import tokenize

        a = self.open()
        return da.from_array(
            a,
            chunks=a.chunks,
            name=f"tiles-{tokenize(self.path, self.correction)}",
            asarray=False,
            lock=False,
            meta=np.empty((0,) * a.ndim, a.dtype),
        )

    def describe(self) -> str:
        if self.correction is None:
            return self.path
        return f"{self.path} (flatfield applied on read)"


def as_tile_source(src) -> TileSource:
    """A TileSource, or a zarr path (read as stored)."""
    return src if isinstance(src, TileSource) else TileSource(str(src))
