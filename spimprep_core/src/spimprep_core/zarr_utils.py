"""zarr helpers."""

from __future__ import annotations

import shutil
from pathlib import Path

import zarr


def compressor(spec: dict | None = None):
    """Blosc codec for the work-dir tile arrays; spec overrides the defaults
    (cname lz4, clevel 5, shuffle bitshuffle; shuffle: noshuffle, shuffle or
    bitshuffle)."""
    spec = {"cname": "lz4", "clevel": 5, "shuffle": "bitshuffle", **(spec or {})}
    return zarr.codecs.BloscCodec(
        cname=spec["cname"],
        clevel=int(spec["clevel"]),
        shuffle=zarr.codecs.BloscShuffle(spec["shuffle"]),
    )


def create_array(
    path, shape, chunks, dtype="uint16", compressor_spec=None, shards=None
):
    """Create (overwrite) a zarr v3 array on local disk (sharded if shards is
    given: one file per shard, holding chunks)."""
    p = Path(path)
    if p.exists():
        shutil.rmtree(p)
    return zarr.create_array(
        store=str(p),
        shape=tuple(int(s) for s in shape),
        chunks=tuple(int(c) for c in chunks),
        shards=None if shards is None else tuple(int(c) for c in shards),
        dtype=dtype,
        compressors=compressor(compressor_spec),
        fill_value=0,
    )
