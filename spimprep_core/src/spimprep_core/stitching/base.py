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
import itertools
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
        max_bytes=int(max_mb * 2**20),
        bytes=0,
        lru=OrderedDict(),
        hits=0,
        misses=0,
        dropped=0,
        peak_bytes=0,
    )


def drop_cached(keys) -> None:
    """Evict these units (e.g. ones no later work of this process reads)."""
    lru = _CACHE["lru"]
    if not lru:
        return
    for k in keys:
        x = lru.pop(k, None)
        if x is not None:
            _CACHE["bytes"] -= x.nbytes
            _CACHE["dropped"] = _CACHE.get("dropped", 0) + 1


def chunk_cache_stats() -> dict:
    st = {k: _CACHE[k] for k in ("hits", "misses", "bytes", "max_bytes")}
    st["dropped"] = _CACHE.get("dropped", 0)
    st["peak_bytes"] = _CACHE.get("peak_bytes", 0)
    return st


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
        if not _CACHE["max_bytes"] or _CACHE["lru"] is None:
            return self._read(tuple(sl))
        # the request is served from whole cache units (blocks of self.chunks;
        # it may span several, e.g. a translation-fusion tile region)
        lo, hi, squeeze = [], [], []
        for s_, n in zip(sl, self.shape):
            if isinstance(s_, slice):
                a, b, step = s_.indices(n)
                if step != 1 or b <= a:
                    return self._read(tuple(sl))
                squeeze.append(slice(None))
            else:
                a = int(s_) % n
                b = a + 1
                squeeze.append(0)
            lo.append(a)
            hi.append(b)
        ranges = [
            range(a // c, (b - 1) // c + 1) for a, b, c in zip(lo, hi, self.chunks)
        ]
        # along axis 1 (z of a (c, z, y, x) tile) consecutive missing units are
        # read with one request
        ax = 1 if self.ndim > 1 else 0
        out = None
        for idx in itertools.product(
            *[r if k != ax else (None,) for k, r in enumerate(ranges)]
        ):
            run = [
                tuple((q if k == ax else idx[k]) * c for k, c in enumerate(self.chunks))
                for q in ranges[ax]
            ]
            for start, x in self._units(run, ax):
                sub, dst = [], []
                for s0, n_, a, b in zip(start, x.shape, lo, hi):
                    u0, u1 = max(a, s0), min(b, s0 + n_)
                    sub.append(slice(u0 - s0, u1 - s0))
                    dst.append(slice(u0 - a, u1 - a))
                if out is None and all(len(r) == 1 for r in ranges):
                    return x[tuple(sub)][tuple(squeeze)]  # a view, no copy
                if out is None:
                    out = np.empty([b - a for a, b in zip(lo, hi)], x.dtype)
                out[tuple(dst)] = x[tuple(sub)]
        return out[tuple(squeeze)]

    def _key(self, start):
        # raw (uncorrected, unscaled) chunks are cached apart from corrected ones
        raw = self.correction is None and self.factors is None
        return (self.source, self.i, self.chunks, tuple(start), raw)

    def cache_keys(self, lo, hi):
        """Cache keys of the units that voxels lo:hi (all axes) touch."""
        ranges = [
            range(a // c, (b - 1) // c + 1) for a, b, c in zip(lo, hi, self.chunks)
        ]
        return [
            self._key(tuple(q * c for q, c in zip(idx, self.chunks)))
            for idx in itertools.product(*ranges)
        ]

    def _units(self, run, ax):
        """(start, unit array) for the cache units at the starts in run
        (consecutive along axis ax); missing consecutive units are read with
        one request and split."""
        lru = _CACHE["lru"]
        keys = [self._key(s) for s in run]
        k = 0
        while k < len(run):
            x = lru.get(keys[k])
            if x is not None:
                lru.move_to_end(keys[k])
                _CACHE["hits"] += 1
                yield run[k], x
                k += 1
                continue
            m = k
            while m + 1 < len(run) and keys[m + 1] not in lru:
                m += 1
            big = self._read(
                tuple(
                    slice(a, min(e + c, n))
                    for a, e, c, n in zip(run[k], run[m], self.chunks, self.shape)
                )
            )
            c = self.chunks[ax]
            for j in range(k, m + 1):
                part = [slice(None)] * big.ndim
                a = run[j][ax] - run[k][ax]
                part[ax] = slice(a, a + c)
                x = big[tuple(part)] if m > k else big
                if m > k:
                    x = np.ascontiguousarray(x)
                x.flags.writeable = False  # shared between blocks
                _CACHE["misses"] += 1
                lru[keys[j]] = x
                _CACHE["bytes"] += x.nbytes
                _CACHE["peak_bytes"] = max(_CACHE["peak_bytes"], _CACHE["bytes"])
                while _CACHE["bytes"] > _CACHE["max_bytes"] and len(lru) > 1:
                    _, old = lru.popitem(last=False)
                    _CACHE["bytes"] -= old.nbytes
                yield run[j], x
            k = m + 1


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
