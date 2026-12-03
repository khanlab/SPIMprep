"""Import Blaze OME-TIFF z-stacks (one file per tile & channel) into a single
zarr array with shape (tiles, channels, z, y, x).

Uses lib.blaze_tif.BlazeTiff, which avoids tifffile's IFD-chain walk and reads
z-slabs with one large sequential read. Work items are (tile, channel, z-slab)
and are processed by a process pool, interleaved across files so that many NFS
streams are in flight at once. Workers are processes (not threads): zarr-python 3
serialises chunk encoding/IO through one event loop per process, so threads
do not scale for writes (~0.3 GB/s), while processes do (~12x). Output chunks are single z-planes (as expected
by the BaSiC fitting, which samples random planes), packed into shards of z_slab
planes so that each work item writes one file (far fewer files on NFS); the
flatfield-apply step rechunks to 3D blocks for fusion.
"""

import json
import os
import queue
import sys
import threading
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
n_readers = int(snakemake.params.get("readers_per_worker", 2))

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
    shards=(1, 1, z_slab, ny, nx),  # one file per work item, written exactly once
    dtype="uint16",
    compressors=zarr.codecs.BloscCodec(
        cname="lz4", clevel=5, shuffle=zarr.codecs.BloscShuffle.bitshuffle
    ),
    overwrite=True,
)
print(out)


# interleave work items so concurrent reads hit different files
tasks = [
    (i_tile, ic, z0)
    for z0 in range(0, nz, z_slab)
    for i_tile in range(len(chunks))
    for ic in range(len(channels))
]


out_path = snakemake.output.zarr


def rescale_inplace(data):
    """same result as (data * float32(rescale)).astype(uint16), but plane by
    plane, so there is no large float32 temporary"""
    for plane in data:
        plane[...] = (plane * np.float32(rescale)).astype(np.uint16)


def read_ahead(next_task, buf, stop):
    """thread: claim tasks from the counter shared by all workers, and read"""
    try:
        while not stop.is_set():
            with next_task.get_lock():
                i = next_task.value
                next_task.value += 1
            if i >= len(tasks):
                break
            i_tile, ic, z0 = tasks[i]
            z1 = min(z0 + z_slab, nz)
            buf.put((tasks[i], readers[(chunks[i_tile], ic)].read(z0, z1)))
    except BaseException as e:  # hand over to the main thread of the worker
        buf.put(e)
    else:
        buf.put(None)


def worker(next_task, results):
    """process: n_readers threads read ahead (I/O releases the GIL) while the
    main thread rescales, compresses and writes"""
    try:
        arr = zarr.open_array(out_path, mode="r+")
        buf = queue.Queue(maxsize=1)  # bounds memory: n_readers + 2 slabs
        stop = threading.Event()
        for _ in range(n_readers):
            threading.Thread(
                target=read_ahead, args=(next_task, buf, stop), daemon=True
            ).start()
        n_running = n_readers
        while n_running:
            item = buf.get()
            if item is None:
                n_running -= 1
                continue
            if isinstance(item, BaseException):
                stop.set()
                raise item
            (i_tile, ic, z0), data = item
            if rescale != 1.0:
                rescale_inplace(data)
            arr[i_tile, ic, z0 : z0 + len(data)] = data
            results.put(data.nbytes)
    except BaseException as e:
        results.put(repr(e))
        raise


total = 0
t0 = time.time()
ctx = mp.get_context("fork")
next_task, results = ctx.Value("q", 0), ctx.Queue()
procs = [ctx.Process(target=worker, args=(next_task, results)) for _ in range(n_threads)]
for p in procs:
    p.start()
try:
    for i in range(len(tasks)):
        while True:
            try:
                res = results.get(timeout=10)
                break
            except queue.Empty:  # e.g. worker killed by the OOM killer
                bad = [p.exitcode for p in procs if p.exitcode not in (None, 0)]
                if bad or not any(p.is_alive() for p in procs):
                    raise RuntimeError(f"import workers died, exit codes {bad}")
        if isinstance(res, str):
            raise RuntimeError(f"import worker failed: {res}")
        total += res
        if i % max(1, len(tasks) // 50) == 0:
            dt = time.time() - t0
            print(
                f"{i+1}/{len(tasks)} slabs, {total/1e9:.1f} GB, "
                f"{total/1e9/dt:.2f} GB/s, {dt:.0f}s",
                flush=True,
            )
    for p in procs:
        p.join()
        if p.exitcode != 0:
            raise RuntimeError(f"import worker exit code {p.exitcode}")
finally:
    for p in procs:  # do not leave workers behind on error / cancellation
        if p.is_alive():
            p.terminate()
dt = time.time() - t0
print(f"imported {total/1e9:.1f} GB in {dt:.1f}s ({total/1e9/dt:.2f} GB/s)")
