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


def open_raw(path):
    """The imported tiles (tile, c, z, y, x) at path, read only: WORK/raw.zarr
    (a zarr array) or WORK/raw_tiff.json (the source TIFFs read in place,
    import.mode direct; same interface and values)."""
    from .io.tiff_tiles import TiffTiles, is_descriptor

    if is_descriptor(path):
        return TiffTiles.open(path)
    import zarr

    return zarr.open_array(str(path), mode="r")


def raw_path(work) -> Path:
    """WORK's imported tiles: raw_tiff.json if the import read the source in
    place (import.mode direct), else raw.zarr."""
    from .io.tiff_tiles import RAW_TIFF

    work = Path(work)
    return work / RAW_TIFF if (work / RAW_TIFF).exists() else work / "raw.zarr"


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
        self.source = source
        self.arr = open_raw(source.path)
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

    def read_many(self, keys, z_block: int = 64) -> list:
        """[self[k] for k in keys], the same values, but reading the bounding box
        of all the keys z_block planes at a time (whole chunks along z), so a
        chunk shared by several keys (e.g. one tile's overlaps with each of its
        neighbours) is decoded once instead of once per key. Keys are indexed as
        in __getitem__ (ints / slices with step >= 1) and must be on one tile.
        Reads the box's chunks between the first and last plane needed in each
        z block: best when the keys cover most of the box in y/x."""
        if getattr(self.arr, "direct", False):
            # source TIFFs read in place (import.mode direct): nothing to decode,
            # so each key reads only its own planes and rows
            t0 = time.perf_counter()
            out = [self[k] for k in keys]
            readstats.add(
                "tile_request", sum(x.nbytes for x in out), time.perf_counter() - t0
            )
            return out
        t0 = time.perf_counter()
        norm = [_as_slices(k, self.shape) for k in keys]
        rng = [[s.indices(n) for s, n in zip(sl, self.shape)] for sl, _ in norm]
        raw = [np.empty([len(range(*r)) for r in rk], self.dtype) for rk in rng]
        live = [k for k, x in enumerate(raw) if x.size]
        if live:
            lo = [min(rng[k][ax][0] for k in live) for ax in range(self.ndim)]
            hi = [max(range(*rng[k][ax])[-1] + 1 for k in live) for ax in range(5)]
            if hi[0] - lo[0] != 1:
                raise ValueError("read_many: all keys must be on one tile")
            cz = int(self.arr.chunks[2])
            zb = cz * max(1, -(-int(z_block) // cz))
            box_c = (slice(lo[0], hi[0]), slice(lo[1], hi[1]))
            box_yx = (slice(lo[3], hi[3]), slice(lo[4], hi[4]))
            for zc in range((lo[2] // cz) * cz, hi[2], zb):
                z0, z1 = max(zc, lo[2]), min(zc + zb, hi[2])
                todo = []  # (key, output planes q0:q1) with planes in [z0, z1)
                for k in live:
                    za, zz, zs = rng[k][2]
                    q0 = max(0, -(-(z0 - za) // zs))
                    q1 = min(len(range(za, zz, zs)), -(-(z1 - za) // zs))
                    if q1 > q0:
                        todo.append((k, q0, q1))
                if not todo:
                    continue
                # only the chunks from the first to the last plane needed
                p0 = min(rng[k][2][0] + q0 * rng[k][2][2] for k, q0, _ in todo)
                p1 = max(rng[k][2][0] + (q1 - 1) * rng[k][2][2] for k, _, q1 in todo)
                z0, z1 = max(z0, (p0 // cz) * cz), p1 + 1
                sel = box_c + (slice(z0, z1),) + box_yx
                block = self.arr[sel]
                readstats.add(
                    "chunk_decoded",
                    readstats.chunk_bytes(
                        sel, self.shape, self.arr.chunks, self.dtype.itemsize
                    ),
                )
                for k, q0, q1 in todo:
                    (ca, cb, cs), (za, _, zs), (ya, yb, ys), (xa, xb, xs) = rng[k][1:]
                    raw[k][:, :, q0:q1] = block[
                        :,
                        slice(ca - lo[1], cb - lo[1], cs),
                        slice(za + q0 * zs - z0, za + (q1 - 1) * zs - z0 + 1, zs),
                        slice(ya - lo[3], yb - lo[3], ys),
                        slice(xa - lo[4], xb - lo[4], xs),
                    ]
        corr = self.source.correction
        out = []
        for (sl, ints), x in zip(norm, raw):
            if corr is not None and x.size:
                x = corr.apply(x, sl[1], sl[3], sl[4])
            if ints:
                x = x.reshape([n for ax, n in enumerate(x.shape) if ax not in ints])
            out.append(x)
        readstats.add(
            "tile_request", sum(x.nbytes for x in out), time.perf_counter() - t0
        )
        return out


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


class PlaneArray:
    """Like TileArray, but reading whole (tile, z) planes from a plane store
    (zarr (k, c, y, x), plane k = index[k]) instead of the tile zarr, with the
    same correction: the same values for the planes it holds. For reads that
    need only a few planes before the tiles are imported (e.g. channel scoring
    from planes read up front, see steps.overlap)."""

    def __init__(self, source: "PlaneSource"):
        import zarr

        self.source = source
        self.shape = tuple(int(n) for n in source.shape)
        self.store = zarr.open_array(str(source.planes), mode="r")
        self.dtype = self.store.dtype
        self.ndim = len(self.shape)
        self.chunks = (1, self.shape[1], 1) + self.shape[3:]
        self._k = {tuple(tz): k for k, tz in enumerate(source.index)}

    def __getitem__(self, key):
        corr = self.source.correction
        sl, ints = _as_slices(key, self.shape)
        rng = [range(*s.indices(n)) for s, n in zip(sl, self.shape)]
        x = np.empty([len(r) for r in rng], self.dtype)
        for a, t in enumerate(rng[0]):
            for b, z in enumerate(rng[2]):
                k = self._k.get((t, z))
                if k is None:
                    raise KeyError(f"plane (tile {t}, z {z}) is not in the store")
                x[a, :, b] = self.store[k][sl[1], sl[3], sl[4]]
        if corr is not None and x.size:
            x = corr.apply(x, sl[1], sl[3], sl[4])
        if ints:
            x = x.reshape([n for ax, n in enumerate(x.shape) if ax not in ints])
        return x


@dataclass(frozen=True)
class PlaneSource(TileSource):
    """A TileSource whose reads come from a plane store (see PlaneArray):
    planes is the store's path, index its (tile, z) per plane, shape the
    tiles' shape (tile, c, z, y, x)."""

    planes: str = ""
    index: tuple = ()
    shape: tuple = ()

    def open(self) -> PlaneArray:
        return PlaneArray(self)


def as_tile_source(src) -> TileSource:
    """A TileSource, or a zarr path (read as stored)."""
    return src if isinstance(src, TileSource) else TileSource(str(src))
