"""Fit a BaSiC (BaSiCPy >= 2, PyTorch backend) flatfield/darkfield model for one
channel, from a random sample of z-planes across all tiles.

Planes are read in parallel with a process pool (one zarr chunk per plane) and
block-averaged on the CPU before being handed to BaSiC, which runs on the GPU
when available (params.device: 'cuda', 'cpu' or 'auto').
"""

import contextlib
import json
import os
import tempfile
import time
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import torch
import zarr
from basicpy import BaSiC
from skimage.measure import block_reduce

in_zarr = snakemake.input.zarr
channel = int(snakemake.params.channel)
max_n_images = int(snakemake.params.max_n_images)
device = snakemake.params.get("device", "auto")
if device == "auto" or (device == "cuda" and not torch.cuda.is_available()):
    if device == "cuda":
        print("CUDA requested but not available, fitting BaSiC on cpu")
    device = "cuda" if torch.cuda.is_available() else "cpu"
# pre-downsampling factor (y,x) applied before fitting; BaSiC then resizes
# to its working_size internally, so this only reduces I/O->GPU transfer
prefactor = int(snakemake.params.get("downsample", 4))

arr = zarr.open_array(in_zarr, mode="r")
n_tiles, n_chans, n_z, n_y, n_x = arr.shape

rng = np.random.default_rng(0)
all_idx = [(t, z) for t in range(n_tiles) for z in range(n_z)]
if len(all_idx) > max_n_images:
    sel = rng.choice(len(all_idx), size=max_n_images, replace=False)
    all_idx = [all_idx[i] for i in sorted(sel)]


def load(tz):
    t, z = tz
    im = zarr.open_array(in_zarr, mode="r")[t, channel, z].astype(np.float32)
    # tile sizes need not be multiples of prefactor (e.g. 434 px): pad with NaN and
    # ignore it, not with zeros (cval=0 made the last column ~half as bright and
    # BaSiC fitted a dark flatfield edge, over-correcting tile edges by up to ~9%)
    return block_reduce(im, (prefactor, prefactor), np.nanmean, cval=np.nan)


t0 = time.time()
with ProcessPoolExecutor(snakemake.threads, mp_context=mp.get_context("fork")) as ex:
    images = np.stack(list(ex.map(load, all_idx, chunksize=16)))
print(f"loaded {images.shape} sample in {time.time()-t0:.1f}s")

basic_opts = dict(snakemake.params.basic_opts or {})
# working_size "tile": fit at the sampled planes' own shape (full tile aspect),
# instead of BaSiC's default square 128 x 128 (which squashes 2560 x 434 tiles)
if basic_opts.get("working_size") == "tile":
    basic_opts["working_size"] = list(images.shape[1:])
# BaSiCPy 2.0 #175: with get_darkfield in the (default) approximate fitting mode
# the iteration counter is overwritten and fits stop early with a NaN
# flatfield, unless max_iterations exceeds the number of images
if (
    basic_opts.get("get_darkfield")
    and basic_opts.get("fitting_mode", "approximate") == "approximate"
):
    basic_opts["max_iterations"] = max(
        int(basic_opts.get("max_iterations", 500)), images.shape[0] + 1000
    )
print("BaSiC options:", basic_opts)


@contextlib.contextmanager
def gpu_lock(active):
    """Node-local lock so that BaSiC fits sharing a GPU run one at a time: the
    per-channel fits of a subject can be scheduled concurrently (e.g. inside a
    slurm group job), and at working size 640 x 109 each needs ~21 GB of GPU
    memory (three at once ran out of memory on a 44 GB L40S). No-op on CPU or
    where fcntl is unavailable (Windows)."""
    try:
        import fcntl
    except ImportError:
        active = False
    if not active:
        yield
        return
    dev = os.environ.get("CUDA_VISIBLE_DEVICES", "0").split(",")[0]
    path = os.path.join(tempfile.gettempdir(), f"spimprep_basic_gpu{dev}.lock")
    with open(path, "w") as fp:
        t = time.time()
        fcntl.flock(fp, fcntl.LOCK_EX)
        if time.time() - t > 1:
            print(f"waited {time.time() - t:.0f}s for the GPU", flush=True)
        try:
            yield
        finally:
            fcntl.flock(fp, fcntl.LOCK_UN)


print(f"fitting BaSiC on {device}...")
t0 = time.time()
with gpu_lock(device == "cuda"):
    basic = BaSiC(device=device, **basic_opts)
    basic.fit(images)
    if not np.all(np.isfinite(basic.flatfield)) and basic_opts.get("get_darkfield"):
        # darkfield estimation can diverge (NaN) in BaSiCPy 2 -- refit without it
        print(
            "WARNING: BaSiC fit gave non-finite flatfield, refitting without darkfield"
        )
        basic_opts["get_darkfield"] = False
        basic = BaSiC(device=device, **basic_opts)
        basic.fit(images)
    if device == "cuda":
        torch.cuda.empty_cache()
if not np.all(np.isfinite(basic.flatfield)):
    raise RuntimeError("BaSiC fit produced non-finite flatfield")
fit_time = time.time() - t0
print(f"fitting BaSiC...done in {fit_time:.1f}s")

print("saving model")
basic.save_model(snakemake.output.model_dir, overwrite=True)
with open(f"{snakemake.output.model_dir}/fit_info.json", "w") as fp:
    json.dump(
        {
            "device": device,
            "fit_time_s": fit_time,
            "n_images": int(images.shape[0]),
            "fit_image_shape": list(images.shape[1:]),
            "full_image_shape": [int(n_y), int(n_x)],
            "prefactor": prefactor,
            "basic_options": {k: v for k, v in basic_opts.items()},
            "darkfield_fitted": bool(basic_opts.get("get_darkfield")),
        },
        fp,
        indent=2,
    )
