"""Apply BaSiC flatfield/darkfield correction to all tiles and channels.

corrected = (raw - darkfield) / flatfield, clipped to uint16 range.

Work items are (tile, channel, z-slab of out_chunks[0] planes), processed with a
process pool (zarr-python 3 does not scale with threads) and written straight into 3D output chunks (avoids a dask rechunk
from plane-chunks to 3D blocks, which needs a lot of memory/scheduler overhead).
"""

import multiprocessing as mp
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import zarr
from skimage.transform import resize

src = zarr.open_array(snakemake.input.zarr, mode="r")
n_tiles, n_chans, n_z, n_y, n_x = src.shape
out_chunks = list(snakemake.params.out_chunks)
z_slab = out_chunks[0]

flats, darks = [], []
for model_dir in snakemake.input.model_dirs:
    profiles = np.load(Path(model_dir) / "profiles.npz")
    flat = profiles["flatfield"].astype(np.float32)
    dark = profiles["darkfield"].astype(np.float32)
    if flat.shape != (n_y, n_x):
        flat = resize(flat, (n_y, n_x), order=1, preserve_range=True)
        dark = resize(dark, (n_y, n_x), order=1, preserve_range=True)
    flats.append(flat.astype(np.float32))
    darks.append(dark.astype(np.float32))

out = zarr.create_array(
    store=snakemake.output.zarr,
    shape=src.shape,
    chunks=[1, 1] + out_chunks,
    dtype="uint16",
    compressors=zarr.codecs.BloscCodec(
        cname="lz4", clevel=5, shuffle=zarr.codecs.BloscShuffle.bitshuffle
    ),
    overwrite=True,
)


_arrs = None


def process(t, c, z0):
    global _arrs
    if _arrs is None:  # open once per worker process
        _arrs = (
            zarr.open_array(snakemake.input.zarr, mode="r"),
            zarr.open_array(snakemake.output.zarr, mode="r+"),
        )
    src, out = _arrs
    z1 = min(z0 + z_slab, n_z)
    im = src[t, c, z0:z1].astype(np.float32)
    im -= darks[c]
    im /= flats[c]
    np.clip(im, 0, 65535, out=im)
    out[t, c, z0:z1] = im.astype(np.uint16)
    return im.size * 2


tasks = [
    (t, c, z0)
    for z0 in range(0, n_z, z_slab)
    for t in range(n_tiles)
    for c in range(n_chans)
]
t0 = time.time()
total = 0
with ProcessPoolExecutor(snakemake.threads, mp_context=mp.get_context("fork")) as ex:
    futs = [ex.submit(process, *task) for task in tasks]
    for i, f in enumerate(as_completed(futs)):
        total += f.result()
        if i % max(1, len(tasks) // 20) == 0:
            print(
                f"{i+1}/{len(tasks)} {total/1e9:.1f} GB {time.time()-t0:.0f}s",
                flush=True,
            )
dt = time.time() - t0
print(f"corrected {total/1e9:.1f} GB in {dt:.1f}s ({total/1e9/dt:.2f} GB/s)")
