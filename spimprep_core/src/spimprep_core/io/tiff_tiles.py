"""The source Blaze TIFFs read in place as the (tile, c, z, y, x) tile array
(import.mode direct): no raw.zarr copy.

The import writes WORK/raw_tiff.json instead of WORK/raw.zarr: the array's
shape, dtype, the chunk and shard shapes raw.zarr would have had, the intensity
rescaling, and each stack's page layout (so worker processes open no TIFF
headers). TiffTiles reads it as an array with raw.zarr's interface (shape,
dtype, chunks, shards, integer / slice indexing) and the same values: rescaled
exactly as the import does. Every later step reads it through
spimprep_core.tiles.open_raw, with the same chunking (so the same dask graphs,
cache units and read order as from raw.zarr).

A read of rows y0:y1 of some planes is one contiguous read per plane (rows are
whole: Blaze tiles are stored a plane at a time), or one read of the whole run
of planes when that is denser. Reads use the handles kept open per thread in
io.blaze_tif.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np

from .blaze_tif import BlazeTiff

RAW_TIFF = "raw_tiff.json"
FORMAT = "spimprep-tiff-tiles"

_OPEN: dict = {}  # per process: (path, mtime_ns) -> TiffTiles


def write_descriptor(
    path, readers: dict, n_tiles: int, n_channels: int, shard, chunk, rescale
) -> dict:
    """Save the descriptor of the tile array read from readers ({(tile,
    channel): BlazeTiff}) with raw.zarr's shard / chunk zyx shapes."""
    r0 = readers[(0, 0)]
    nz, ny, nx = r0.shape
    desc = {
        "format": FORMAT,
        "version": 1,
        "shape": [n_tiles, n_channels, nz, ny, nx],
        "dtype": np.dtype(np.uint16).str,
        "source_dtype": r0.dtype.str,
        "chunks": [1, 1] + [int(c) for c in chunk],
        "shards": [1, 1] + [int(c) for c in shard],
        "intensity_rescaling": float(rescale),
        "stacks": [
            [readers[(t, c)].record() for c in range(n_channels)]
            for t in range(n_tiles)
        ],
    }
    for t in range(n_tiles):
        for c in range(n_channels):
            st = os.stat(readers[(t, c)].path)
            desc["stacks"][t][c]["stat"] = [st.st_size, st.st_mtime_ns]
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(json.dumps(desc))
    os.replace(tmp, path)
    return desc


def rescale_shift(rescale: float) -> int | None:
    """k if rescale is 2**-k (0 < k < 16), else None: then (x * rescale) ->
    uint16 truncates an exact quotient, i.e. is x >> k (same values, no float
    pass)."""
    m, e = np.frexp(float(rescale))
    return int(1 - e) if m == 0.5 and 0 < 1 - e < 16 else None


def is_descriptor(path) -> bool:
    return str(path).endswith(".json")


class TiffTiles:
    """Array-like (tile, c, z, y, x) view of the source stacks of a
    descriptor (see write_descriptor); values as the import writes them."""

    def __init__(self, path):
        self.path = str(path)
        desc = json.loads(Path(self.path).read_text())
        if desc.get("format") != FORMAT:
            raise ValueError(f"{self.path}: not a {FORMAT} descriptor")
        self.desc = desc
        self.shape = tuple(int(n) for n in desc["shape"])
        self.ndim = len(self.shape)
        self.dtype = np.dtype(desc["dtype"])
        self.chunks = tuple(int(c) for c in desc["chunks"])
        self.shards = tuple(int(c) for c in desc["shards"])
        self.rescale = float(desc.get("intensity_rescaling", 1.0))
        self._shift = rescale_shift(self.rescale)
        self.direct = True  # read only what each request needs (no decoding)
        self.stacks = [
            [BlazeTiff.from_record(r) for r in row] for row in desc["stacks"]
        ]

    @classmethod
    def open(cls, path) -> "TiffTiles":
        """The array of descriptor path, once per process (and descriptor
        version)."""
        key = (str(path), os.stat(path).st_mtime_ns)
        a = _OPEN.get(key)
        if a is None:
            a = _OPEN[key] = cls(path)
        return a

    def check_sources(self) -> list:
        """Source stacks missing or changed (size / mtime) since the import."""
        bad = []
        for row, recs in zip(self.stacks, self.desc["stacks"]):
            for r, rec in zip(row, recs):
                try:
                    st = os.stat(r.path)
                except OSError:
                    bad.append(f"{r.path}: missing")
                    continue
                if [st.st_size, st.st_mtime_ns] != list(rec.get("stat") or []):
                    bad.append(f"{r.path}: changed since the import")
        return bad

    def nbytes_source(self) -> int:
        return math.prod(int(n) for n in self.shape) * self.dtype.itemsize

    def _convert(self, x: np.ndarray) -> np.ndarray:
        # as import_tiles._import_slab: (x * rescale) -> uint16, else as is
        if self.rescale != 1.0:
            if self._shift is not None and x.dtype == np.uint16:
                return np.right_shift(x, self._shift)
            return (x * np.float32(self.rescale)).astype(np.uint16)
        return x.astype(np.uint16, copy=False)

    def __getitem__(self, key):
        from ..tiles import _as_slices

        sl, ints = _as_slices(key, self.shape)
        rng = [range(*s.indices(n)) for s, n in zip(sl, self.shape)]
        out = np.empty([len(r) for r in rng], self.dtype)
        rz, ry, rx = rng[2], rng[3], rng[4]
        if out.size:
            y0, y1 = ry[0], ry[-1] + 1
            xs = slice(rx[0], rx[-1] + 1, rx.step)
            for a, t in enumerate(rng[0]):
                for b, c in enumerate(rng[1]):
                    x = self.stacks[t][c].read_rows(rz[0], rz[-1] + 1, rz.step, y0, y1)
                    out[a, b] = self._convert(x[:, :: ry.step, xs])
        if ints:
            out = out.reshape([n for ax, n in enumerate(out.shape) if ax not in ints])
        return out
