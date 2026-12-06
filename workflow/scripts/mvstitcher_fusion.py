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
import sys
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
chunk = fusion_opts.get("output_chunksize", {"z": 256, "y": 256, "x": 256})
output_chunksize = {d: int(chunk[d]) for d in ("z", "y", "x")}

if backend == "cupy":
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
    from lib.gpu_utils import preload_pip_cuda_libs

    preload_pip_cuda_libs()
    try:
        import cupy

        if cupy.cuda.runtime.getDeviceCount() < 1:
            raise RuntimeError("no CUDA device")
    except Exception as err:  # not installed, or no usable GPU on this node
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

reg_channel = metadata["channels"][snakemake.params.reg_channel_index]
affines_npz = np.load(snakemake.input.affines)

sims = []
for i_tile in metadata["chunks"]:
    key = f"tile-{i_tile}_chan-{reg_channel}_z-0000"
    sim = si_utils.get_sim_from_array(
        darr[i_tile],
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


# one persistent pool for all batches (creating a pool per batch wastes worker
# start-up time and leaves workers idle at the tail of every batch)
if pool_type == "threads":
    executor = ThreadPoolExecutor(n_workers)
else:
    executor = ProcessPoolExecutor(n_workers, mp_context=mp.get_context("fork"))


def batch_func(func, block_ids):
    list(executor.map(func, block_ids))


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
executor.shutdown()
print(f"fusion ({backend}, {n_workers} {pool_type}) took {time.time()-t0:.1f}s")
