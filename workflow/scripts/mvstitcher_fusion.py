"""Fuse registered tiles with multiview-stitcher, chunk-by-chunk, directly into
an OME-Zarr (with pyramid).

Fusion runs on the GPU with fusion_opts.backend='cupy' (multiview-stitcher
>= 0.1.64 with the gpu-cuda12 extra), or on the CPU with 'numpy'. Output blocks
are processed in batches by a pool of workers (processes by default; each block
reads its input region, resamples, blends and writes its own zarr chunk(s)).
"""

import json
import multiprocessing as mp
import os
import shutil
import socket
import subprocess
import sys
import threading
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import dask
import dask.array as da
import numpy as np
from multiview_stitcher import fusion, io, msi_utils, param_utils
from multiview_stitcher import spatial_image_utils as si_utils

fusion_opts = dict(snakemake.params.fusion_opts)
backend = snakemake.params.get("backend", fusion_opts.get("backend", "numpy"))
n_workers = int(snakemake.params.get("n_workers", snakemake.threads))
pool_type = fusion_opts.get("pool", "processes")
# fork on Linux (workers inherit fuse_chunk without pickling); spawn elsewhere
start_method = fusion_opts.get(
    "start_method", "fork" if sys.platform.startswith("linux") else "spawn"
)
chunk = fusion_opts.get("output_chunksize", {"z": 256, "y": 256, "x": 256})
output_chunksize = {d: int(chunk[d]) for d in ("z", "y", "x")}

if backend == "cupy":
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
    from lib.gpu_utils import preload_pip_cuda_libs

    preload_pip_cuda_libs()
    # check for a usable GPU in a subprocess: initialising CUDA in this process
    # would break the forked fusion workers (CUDA does not survive fork)
    check = subprocess.run(
        [
            sys.executable,
            "-c",
            "import cupy; assert cupy.cuda.runtime.getDeviceCount() > 0",
        ],
        capture_output=True,
        text=True,
    )
    if check.returncode != 0:
        err = (check.stderr.strip().splitlines() or ["unknown error"])[-1]
        print(
            f"cupy/GPU not usable ({err}), falling back to numpy backend "
            f"with {snakemake.threads} workers"
        )
        backend = "numpy"
        n_workers = snakemake.threads

if backend != "cupy":
    # multiview-stitcher (0.1.64) calls clear_cupy_memory() after every block
    # whenever cupy is importable, even with backend='numpy'; on a node without
    # an allocated GPU that raises CUDARuntimeError. Only collect garbage then.
    import gc

    from multiview_stitcher import misc_utils
    from multiview_stitcher import weights as mvs_weights

    def _clear_memory_cpu():
        gc.collect()
        return False

    misc_utils.clear_cupy_memory = _clear_memory_cpu
    mvs_weights.clear_cupy_memory = _clear_memory_cpu

# inner dask graphs (per output block) are small; keep them single-threaded
# inside each worker so parallelism comes from the block pool
dask.config.set(scheduler="single-threaded")

darr = da.from_zarr(snakemake.input.zarr)
n_tiles, n_chans, n_z, n_y, n_x = darr.shape

with open(snakemake.input.metadata_json) as fp:
    metadata = json.load(fp)

reg_channel = metadata["channels"][0]  # tile offsets are the same for every channel
affines_npz = np.load(snakemake.input.affines)

# per-tile intensity gains (estimate_tile_gains), applied lazily per chunk:
# tile <- tile * exp(-log_gain[tile, channel, z])
tile_scale = None
if snakemake.input.get("gains"):
    gz = np.load(snakemake.input.gains)
    log_gains = gz["log_gains"]  # (tiles, channels, z_bins)
    gain_tiles = [int(t) for t in gz["tiles"]]
    zb = int(gz["z_bin_size"])
    centers = gz["z_bin_starts"] + zb / 2.0
    zz = np.arange(n_z)

    def tile_scale(i_tile):
        lg = log_gains[gain_tiles.index(int(i_tile))]  # (c, bins)
        if lg.shape[1] > 1:
            lg = np.stack([np.interp(zz, centers, lg[c]) for c in range(lg.shape[0])])
            f = np.exp(-lg)[:, :, None, None]  # (c, z, 1, 1)
        else:
            f = np.exp(-lg[:, 0])[:, None, None, None]  # (c, 1, 1, 1)
        return f.astype(np.float32)

    print(
        f"applying tile gains ({str(gz['mode'])}): range "
        f"{np.exp(-log_gains.max()):.3f}-{np.exp(-log_gains.min()):.3f}",
        flush=True,
    )


def tile_data(i_tile):
    data = darr[i_tile]
    if tile_scale is None:
        return data
    dtype = data.dtype
    scaled = data.astype(np.float32) * tile_scale(i_tile)
    if np.issubdtype(dtype, np.integer):
        info = np.iinfo(dtype)
        scaled = scaled.round().clip(info.min, info.max)
    return scaled.astype(dtype)


sims = []
for i_tile in metadata["chunks"]:
    key = f"tile-{i_tile}_chan-{reg_channel}_z-0000"
    sim = si_utils.get_sim_from_array(
        tile_data(i_tile),
        dims=["c", "z", "y", "x"],
        scale={
            "z": metadata["physical_size_z"],
            "y": metadata["physical_size_y"],
            "x": metadata["physical_size_x"],
        },
        translation={
            "z": -metadata["lookup_tile_offset_z"][key],
            "y": -metadata["lookup_tile_offset_y"][key],
            "x": metadata["lookup_tile_offset_x"][key],
        },
        c_coords=snakemake.params.channels,
        transform_key=io.METADATA_TRANSFORM_KEY,
    )
    si_utils.set_sim_affine(
        sim,
        param_utils.affine_to_xaffine(affines_npz[f"tile_{i_tile}"]),
        transform_key="affine_registered",
    )
    sims.append(sim)

# use affine_metadata (ie affines without registration) to get overall bounding box
output_stack_properties = fusion.calc_fusion_stack_properties(
    sims,
    params=[
        si_utils.get_affine_from_sim(s, transform_key="affine_metadata") for s in sims
    ],
    spacing=si_utils.get_spacing_from_sim(sims[0]),
    mode="union",
)
print("output_stack_properties", output_stack_properties)


sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from lib import fusion_pool  # noqa: E402

# dispatch: "initializer" (default) gives fuse_chunk to each worker once and then
# sends only block ids; "per_task" pickles fuse_chunk (all tile images) for every
# block, which was the bottleneck (see lib/fusion_pool.py). Kept for benchmarks.
dispatch = fusion_opts.get("dispatch", "initializer")

# one persistent pool for all batches, created at the first batch (when
# fuse_chunk is known)
executor = None


batch_times = []


def start_pool(func):
    global executor
    if pool_type == "threads":
        fusion_pool.init(func)
        executor = ThreadPoolExecutor(n_workers)
    elif dispatch == "initializer":
        executor = ProcessPoolExecutor(
            n_workers,
            mp_context=mp.get_context(start_method),
            initializer=fusion_pool.init,
            initargs=(func,),
        )
    else:
        executor = ProcessPoolExecutor(
            n_workers, mp_context=mp.get_context(start_method)
        )
    # start all workers now, before the GPU sampling thread exists
    list(executor.map(fusion_pool.noop, range(n_workers)))
    if backend == "cupy" and shutil.which("nvidia-smi"):
        threading.Thread(target=sample_gpu, daemon=True).start()


def batch_func(func, block_ids):
    tb = time.time()
    if executor is None:
        start_pool(func)
        batch_func.func = func
    if dispatch == "per_task" or func is not batch_func.func:
        list(executor.map(func, block_ids))
    else:
        list(executor.map(fusion_pool.run, block_ids))
    batch_times.append((len(block_ids), time.time() - tb))


# sample GPU utilisation/memory every 10 s (nvidia-smi) while fusing
gpu_samples = []
stop_sampling = threading.Event()


def sample_gpu():
    cmd = [
        "nvidia-smi",
        "--query-gpu=utilization.gpu,memory.used",
        "--format=csv,noheader,nounits",
    ]
    dev = os.environ.get("CUDA_VISIBLE_DEVICES", "").split(",")[0]
    if dev:
        cmd += ["-i", dev]
    while not stop_sampling.wait(float(os.environ.get("FUSION_GPU_SAMPLE_S", 10))):
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=20)
            util, mem = (
                float(v) for v in out.stdout.strip().splitlines()[0].split(",")
            )
            gpu_samples.append((time.time() - t0, util, mem))
        except Exception:
            pass


t0 = time.time()
fused = fusion.fuse(
    sims,
    transform_key="affine_registered",
    output_stack_properties=output_stack_properties,
    output_chunksize=output_chunksize,
    backend=backend,
    output_zarr_url=snakemake.output.zarr,
    zarr_options={"ome_zarr": True, "ngff_version": "0.4"},
    batch_options={"batch_func": batch_func, "n_batch": n_workers * 8},
)
if executor is not None:
    executor.shutdown()
stop_sampling.set()
elapsed = time.time() - t0
print(f"fusion ({backend}, {n_workers} {pool_type}) took {elapsed:.1f}s")

# summary for CPU/GPU comparisons
shape = output_stack_properties["shape"]
n_vox = int(n_chans * np.prod([int(shape[d]) for d in ("z", "y", "x")]))
bt = np.array([t for _, t in batch_times]) if batch_times else np.array([np.nan])
stats = {
    "host": socket.gethostname(),
    "backend": backend,
    "n_workers": n_workers,
    "pool": pool_type,
    "dispatch": dispatch,
    "threads": snakemake.threads,
    "n_tiles": len(sims),
    "output_shape_czyx": [n_chans] + [int(shape[d]) for d in ("z", "y", "x")],
    "output_chunksize_zyx": [output_chunksize[d] for d in ("z", "y", "x")],
    "n_blocks": int(sum(n for n, _ in batch_times)),
    "n_batches": len(batch_times),
    "seconds": round(elapsed, 1),
    "mvox_per_s": round(n_vox / elapsed / 1e6, 2),
    "batch_seconds": {
        "median": float(np.median(bt)),
        "min": float(np.min(bt)),
        "max": float(np.max(bt)),
    },
}
if gpu_samples:
    g = np.array(gpu_samples)
    stats["gpu"] = {
        "n_samples": len(g),
        "util_percent_mean": round(float(g[:, 1].mean()), 1),
        "util_percent_median": round(float(np.median(g[:, 1])), 1),
        "util_percent_max": float(g[:, 1].max()),
        "frac_samples_util_below_20": round(float((g[:, 1] < 20).mean()), 3),
        "mem_used_mib_max": float(g[:, 2].max()),
    }
print(json.dumps(stats, indent=1))
os.makedirs(os.path.dirname(snakemake.params.stats_json) or ".", exist_ok=True)
with open(snakemake.params.stats_json, "w") as fp:
    json.dump(stats, fp, indent=1)
