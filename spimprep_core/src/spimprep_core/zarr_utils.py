"""zarr helpers."""

from __future__ import annotations

import shutil
from pathlib import Path

import zarr


def compressor():
    return zarr.codecs.BloscCodec(
        cname="lz4", clevel=5, shuffle=zarr.codecs.BloscShuffle.bitshuffle
    )


def create_array(path, shape, chunks, dtype="uint16"):
    """Create (overwrite) a zarr v3 array on local disk."""
    p = Path(path)
    if p.exists():
        shutil.rmtree(p)
    return zarr.create_array(
        store=str(p),
        shape=tuple(int(s) for s in shape),
        chunks=tuple(int(c) for c in chunks),
        dtype=dtype,
        compressors=compressor(),
        fill_value=0,
    )
