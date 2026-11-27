"""Import Blaze OME-TIFF z-stacks (one file per tile & channel) into a single
zarr array with shape (tiles, channels, z, y, x).

Uses lib.blaze_tif.BlazeTiff, which avoids tifffile's IFD-chain walk and reads
z-slabs with one large sequential read. Work items are (tile, channel, z-slab)
and are processed by a thread pool, interleaved across files so that many NFS
streams are in flight at once. Workers are processes (not threads): zarr-python 3
serialises chunk encoding/IO through one event loop per process, so threads
do not scale for writes (~0.3 GB/s), while processes do (~12x). Output chunks are single z-planes (as expected
by the BaSiC fitting, which samples random planes); the flatfield-apply step
rechunks to 3D blocks for fusion.
"""

import json
import os
import sys
import time
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed

import numpy as np
import zarr

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from lib.blaze_tif import BlazeTiff  # noqa: E402

with open(snakemake.input.metadata_json) as fp:
    metadata = json.load(fp)

ome_dir = snakemake.params.ome_dir
rescale = float(snakemake.params.intensity_rescaling)
z_slab = int(snakemake.params.z_slab)
n_threads = int(snakemake.threads)

chunks = metadata["chunks"]
tile_files = metadata["tile_files"]
channels = metadata["channels"]

t0 = time.time()
readers = {}
with ThreadPoolExecutor(n_threads) as ex:
    futs = {
        ex.submit(BlazeTiff, os.path.join(ome_dir, tile_files[str(t)][ic])): (t, ic)
        for t in chunks
        for ic in range(len(channels))
    }
    for f in as_completed(futs):
        readers[futs[f]] = f.result()
print(f"opened {len(readers)} tif files in {time.time()-t0:.1f}s")
print(f"fast path used for {sum(r.fast for r in readers.values())}/{len(readers)}")

nz, ny, nx = readers[(chunks[0], 0)].shape
for r in readers.values():
    assert r.shape == (nz, ny, nx), (r.path, r.shape)

shape = (len(chunks), len(channels), nz, ny, nx)
out = zarr.create_array(
    store=snakemake.output.zarr,
    shape=shape,
    chunks=(1, 1, 1, ny, nx),
    dtype="uint16",
    compressors=zarr.codecs.BloscCodec(
        cname="lz4", clevel=5, shuffle=zarr.codecs.BloscShuffle.bitshuffle
    ),
    overwrite=True,
)
print(out)


out_path = snakemake.output.zarr
_out = None


def process(i_tile, ic, z0):
    global _out
    if _out is None:  # open once per worker process
        _out = zarr.open_array(out_path, mode="r+")
    z1 = min(z0 + z_slab, nz)
    data = readers[(chunks[i_tile], ic)].read(z0, z1)
    if rescale != 1.0:
        data = (data * np.float32(rescale)).astype(np.uint16)
    _out[i_tile, ic, z0:z1] = data
    return data.nbytes


# interleave work items so concurrent reads hit different files
tasks = [
    (i_tile, ic, z0)
    for z0 in range(0, nz, z_slab)
    for i_tile in range(len(chunks))
    for ic in range(len(channels))
]
total = 0
t0 = time.time()
with ProcessPoolExecutor(n_threads, mp_context=mp.get_context("fork")) as ex:
    futs = [ex.submit(process, *t) for t in tasks]
    for i, f in enumerate(as_completed(futs)):
        total += f.result()
        if i % max(1, len(tasks) // 50) == 0:
            dt = time.time() - t0
            print(
                f"{i+1}/{len(tasks)} slabs, {total/1e9:.1f} GB, "
                f"{total/1e9/dt:.2f} GB/s, {dt:.0f}s",
                flush=True,
            )
dt = time.time() - t0
print(f"imported {total/1e9:.1f} GB in {dt:.1f}s ({total/1e9/dt:.2f} GB/s)")
