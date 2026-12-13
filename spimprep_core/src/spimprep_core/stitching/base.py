"""Backend-independent stitching API.

A backend registers tiles (stage positions -> per-tile affines) and fuses them
into an OME-Zarr. It only sees a TileSet (lazy tile arrays, world origins,
spacing, channel names, optional intensity gains) and plain numpy affines, so a
different implementation (e.g. a compiled core) can replace multiview-stitcher
without touching the rest of the pipeline.

Geometry: world coordinates in micrometres, zyx. Voxel p of tile i is at
A_i @ (origin_i + spacing * p), with A_i the (4, 4) registration affine
(identity before registration).
"""

from __future__ import annotations

import abc
import time
from dataclasses import dataclass, field
from typing import Callable

import numpy as np


@dataclass
class TileSet:
    data: object  # dask array (tile, c, z, y, x)
    origins: np.ndarray  # (n_tiles, 3) world origin, zyx (um)
    spacing: np.ndarray  # (3,) zyx (um)
    channels: list
    tile_scale: Callable | None = None  # i_tile -> float32 factors (c, z|1, 1, 1)
    source: str | None = None  # zarr path of data (for cached chunk reads)
    # flatfield applied to source on read (spimprep_core.tiles.Correction);
    # data is already corrected
    correction: object | None = None

    @property
    def n_tiles(self) -> int:
        return int(self.data.shape[0])

    def tile(self, i: int, apply_gains: bool = True, cached: bool = False):
        """Tile i as a lazy (c, z, y, x) array, with intensity gains applied.

        cached: read chunks through a per-process LRU cache of decoded (and
        gain-scaled) chunks (see set_chunk_cache), for fusion, where every
        input chunk is needed by several output blocks."""
        data = self.data[i]
        import dask.array as da

        if cached and self.source is not None:
            f = None
            if self.tile_scale is not None and apply_gains:
                f = np.asarray(self.tile_scale(i), np.float32)
            reader = CachedTileReader(
                self.source,
                i,
                data.shape,
                data.dtype,
                f,
                chunks=data.chunksize,
                correction=self.correction,
            )
            return da.from_array(
                reader,
                chunks=data.chunks,
                name=f"cachedtile-{reader.token()}",
                asarray=False,
                lock=False,
                meta=np.empty((0,) * data.ndim, data.dtype),
            )
        if self.tile_scale is None or not apply_gains:
            return data

        f = np.asarray(self.tile_scale(i), np.float32)  # (c, z|1, 1, 1)
        fchunks = tuple(
            data.chunks[k] if f.shape[k] > 1 else (1,) for k in range(f.ndim)
        )
        return da.map_blocks(
            _scale_block, data, da.from_array(f, chunks=fchunks), dtype=data.dtype
        )


def _scale_block(x, f):
    """x * f (float32), rounded half to even and clipped to x's integer range,
    in x's dtype: the same values as (x.astype(float32) * f).round().clip()
    .astype(x.dtype), with one float buffer instead of four."""
    y = x.astype(np.float32)
    y *= f
    if np.issubdtype(x.dtype, np.integer):
        info = np.iinfo(x.dtype)
        np.rint(y, out=y)
        np.clip(y, info.min, info.max, out=y)
    return y.astype(x.dtype, copy=False)


_CACHE = {"max_bytes": 0, "bytes": 0, "lru": None, "arrays": {}, "hits": 0, "misses": 0}


def set_chunk_cache(max_mb: float) -> None:
    """Size of this process's cache of decoded tile chunks (0: off)."""
    from collections import OrderedDict

    _CACHE.update(
        max_bytes=int(max_mb * 2**20), bytes=0, lru=OrderedDict(), hits=0, misses=0
    )


def chunk_cache_stats() -> dict:
    return {k: _CACHE[k] for k in ("hits", "misses", "bytes", "max_bytes")}


class CachedTileReader:
    """Array-like (c, z, y, x) view of tile i of a (tile, c, z, y, x) zarr whose
    __getitem__ returns decoded, flatfield-corrected (correction), gain-scaled
    chunks and keeps the most recently used ones per process (picklable: holds
    only the path, the factors and the correction's model paths)."""

    def __init__(
        self, source, i, shape, dtype, factors=None, chunks=None, correction=None
    ):
        self.source = str(source)
        self.i = int(i)
        self.shape = tuple(int(n) for n in shape)
        self.chunks = tuple(int(c) for c in (chunks or shape))  # regular chunk shape
        self.dtype = np.dtype(dtype)
        self.ndim = len(self.shape)
        self.factors = factors  # (c, z|1, 1, 1) float32 or None
        self.correction = correction  # spimprep_core.tiles.Correction or None

    def token(self):
        from dask.base import tokenize

        return tokenize(self.source, self.i, self.shape, self.factors, self.correction)

    def _array(self):
        arr = _CACHE["arrays"].get(self.source)
        if arr is None:
            import zarr

            arr = _CACHE["arrays"][self.source] = zarr.open_array(self.source, mode="r")
        return arr

    def _read(self, sl):
        from .. import readstats

        t0 = time.perf_counter()
        full = tuple(s_ if isinstance(s_, slice) else slice(s_, s_ + 1) for s_ in sl)
        arr = self._array()
        x = arr[(self.i,) + full]
        f = None
        if self.factors is not None:
            f = self.factors[full[0]]
            if f.shape[1] > 1:
                f = f[:, full[1]]
        if self.correction is not None and x.size:
            # flatfield and gains in one float pass (same values as two)
            x = self.correction.apply(x, full[0], full[2], full[3], factors=f)
        elif f is not None:
            x = _scale_block(x, f)
        readstats.request(
            (self.i,) + full,
            arr.shape,
            arr.chunks,
            arr.dtype.itemsize,
            x.nbytes,
            time.perf_counter() - t0,
        )
        return x[tuple(slice(None) if isinstance(s_, slice) else 0 for s_ in sl)]

    def __getitem__(self, sl):
        if not isinstance(sl, tuple):
            sl = (sl,)
        sl = sl + (slice(None),) * (self.ndim - len(sl))
        lru = _CACHE["lru"]
        if not _CACHE["max_bytes"] or lru is None:
            return self._read(tuple(sl))
        # dask fuses later slicing into the read, so requests are sub-regions
        # (ints or slices) of one chunk: read and cache that whole chunk
        start, stop, sub = [], [], []
        for s_, n, c in zip(sl, self.shape, self.chunks):
            if isinstance(s_, slice):
                a, b, step = s_.indices(n)
                if step != 1:
                    return self._read(tuple(sl))
                lo = (a // c) * c
                if b > a and (b - 1) // c != a // c:
                    return self._read(tuple(sl))  # spans chunks: no caching
                sub.append(slice(a - lo, b - lo, step))
            else:
                a = int(s_) % n
                lo = (a // c) * c
                sub.append(a - lo)
            start.append(lo)
            stop.append(min(lo + c, n))
        # raw (uncorrected, unscaled) chunks are cached apart from corrected ones
        raw = self.correction is None and self.factors is None
        key = (self.source, self.i, tuple(start), raw)
        x = lru.get(key)
        if x is not None:
            lru.move_to_end(key)
            _CACHE["hits"] += 1
        else:
            _CACHE["misses"] += 1
            x = self._read(tuple(slice(a, b) for a, b in zip(start, stop)))
            x.flags.writeable = False  # shared between blocks
            lru[key] = x
            _CACHE["bytes"] += x.nbytes
            while _CACHE["bytes"] > _CACHE["max_bytes"] and len(lru) > 1:
                _, old = lru.popitem(last=False)
                _CACHE["bytes"] -= old.nbytes
        return x[tuple(sub)]


@dataclass
class RegistrationResult:
    affines: np.ndarray  # (n_tiles, 4, 4)
    info: dict = field(default_factory=dict)


class StitchBackend(abc.ABC):
    name: str = "base"

    @abc.abstractmethod
    def register(
        self,
        tiles: TileSet,
        reg_channel: int,
        include: list,
        opts: dict,
    ) -> RegistrationResult:
        """Affines for all tiles; tiles with include[i] False get identity."""

    @abc.abstractmethod
    def fuse(
        self,
        tiles: TileSet,
        affines: np.ndarray,
        out_path: str,
        opts: dict,
        n_workers: int,
    ) -> dict:
        """Fuse into a multiscale OME-Zarr at out_path; returns run statistics."""

    def fuse_box(
        self,
        tiles: TileSet,
        affines: np.ndarray | None,
        origin,
        spacing,
        shape,
        registered: bool = True,
    ) -> np.ndarray:
        """Optional (QC report): one output box (world origin, spacing, shape;
        zyx) as a (c, z, y, x) array, with the registration or at the stage
        positions (registered=False)."""
        raise NotImplementedError


def gain_scaler(gains_npz, n_z: int):
    """tile_scale(i_tile) -> float32 factors (c, z or 1, 1, 1) from a tile gains
    npz (tile <- tile * exp(-log_gain[tile, channel, z])), or None."""
    if not gains_npz:
        return None
    gz = np.load(gains_npz)
    log_gains = gz["log_gains"]  # (tiles, channels, z_bins)
    gain_tiles = [int(t) for t in gz["tiles"]]
    zb = int(gz["z_bin_size"])
    centers = gz["z_bin_starts"] + zb / 2.0
    return _GainScaler(log_gains, gain_tiles, centers, n_z)


class _GainScaler:
    """Picklable (spawned workers get a copy)."""

    def __init__(self, log_gains, gain_tiles, centers, n_z):
        self.log_gains = np.asarray(log_gains)
        self.gain_tiles = list(gain_tiles)
        self.centers = np.asarray(centers, float)
        self.n_z = int(n_z)

    def __call__(self, i_tile):
        lg = self.log_gains[self.gain_tiles.index(int(i_tile))]  # (c, bins)
        if lg.shape[1] > 1:
            zz = np.arange(self.n_z)
            lg = np.stack(
                [np.interp(zz, self.centers, lg[c]) for c in range(lg.shape[0])]
            )
            f = np.exp(-lg)[:, :, None, None]
        else:
            f = np.exp(-lg[:, 0])[:, None, None, None]
        return f.astype(np.float32)


_BACKENDS: dict = {}


def register_backend(name: str, factory: Callable[[], StitchBackend]) -> None:
    _BACKENDS[name] = factory


def get_backend(name: str = "multiview-stitcher") -> StitchBackend:
    if name not in _BACKENDS:
        # built-in backends register themselves on import
        from . import mvstitcher  # noqa: F401
    if name not in _BACKENDS:
        raise ValueError(
            f"unknown stitching backend {name!r}; have {sorted(_BACKENDS)}"
        )
    return _BACKENDS[name]()
