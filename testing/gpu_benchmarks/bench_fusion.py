"""Benchmark multiview-stitcher chunked fusion (CPU numpy vs GPU cupy) on a
z-slab subregion of the flatfield-corrected tiles, using the registered affines.

usage: bench_fusion.py <flatcorr.zarr> <metadata.json> <affines.npz> <out.zarr>
         --backend numpy|cupy --workers N --pool threads|processes
         --z0 Z --nz NZ --channel C [--chunk 256]
"""

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import dask
import dask.array as da
import numpy as np
from multiview_stitcher import fusion, io, param_utils
from multiview_stitcher import spatial_image_utils as si_utils

ap = argparse.ArgumentParser()
ap.add_argument("zarr")
ap.add_argument("metadata")
ap.add_argument("affines")
ap.add_argument("out")
ap.add_argument("--backend", default="cupy")
ap.add_argument("--workers", type=int, default=8)
ap.add_argument("--pool", default="threads")
ap.add_argument("--z0", type=int, default=1024)
ap.add_argument("--nz", type=int, default=256)
ap.add_argument("--channel", type=int, default=1)
ap.add_argument("--chunk", type=int, default=256)
ap.add_argument("--reg-channel-index", type=int, default=1)
args = ap.parse_args()
import sys

sys.path.insert(0, "/tmp/SPIMprep/workflow")
from lib.gpu_utils import preload_pip_cuda_libs

preload_pip_cuda_libs()

dask.config.set(scheduler="single-threaded")

darr = da.from_zarr(args.zarr)
with open(args.metadata) as fp:
    md = json.load(fp)
aff = np.load(args.affines)
reg_channel = md["channels"][args.reg_channel_index]

sims = []
for i_tile in md["chunks"]:
    key = f"tile-{i_tile}_chan-{reg_channel}_z-0000"
    sim = si_utils.get_sim_from_array(
        darr[i_tile, args.channel : args.channel + 1],
        dims=["c", "z", "y", "x"],
        scale={
            "z": md["physical_size_z"],
            "y": md["physical_size_y"],
            "x": md["physical_size_x"],
        },
        translation={
            "z": -md["lookup_tile_offset_z"][key],
            "y": -md["lookup_tile_offset_y"][key],
            "x": md["lookup_tile_offset_x"][key],
        },
        c_coords=[str(args.channel)],
        transform_key=io.METADATA_TRANSFORM_KEY,
    )
    si_utils.set_sim_affine(
        sim,
        param_utils.affine_to_xaffine(aff[f"tile_{i_tile}"]),
        transform_key="affine_registered",
    )
    sims.append(sim)

osp = fusion.calc_fusion_stack_properties(
    sims,
    params=[
        si_utils.get_affine_from_sim(s, transform_key="affine_metadata") for s in sims
    ],
    spacing=si_utils.get_spacing_from_sim(sims[0]),
    mode="union",
)
# restrict to a z-slab
osp["origin"]["z"] = osp["origin"]["z"] + args.z0 * osp["spacing"]["z"]
osp["shape"]["z"] = args.nz
print("output stack", {k: dict(v) for k, v in osp.items()})
nvox = int(np.prod([osp["shape"][d] for d in "zyx"]))


import multiprocessing as mp

if args.pool == "threads":
    executor = ThreadPoolExecutor(args.workers)
elif args.pool == "processes_perbatch":
    executor = None
else:
    executor = ProcessPoolExecutor(args.workers, mp_context=mp.get_context("fork"))


def batch_func(func, block_ids):
    if executor is None:
        with ProcessPoolExecutor(args.workers) as ex:
            list(ex.map(func, block_ids))
    else:
        list(executor.map(func, block_ids))


t0 = time.time()
fusion.fuse(
    sims,
    transform_key="affine_registered",
    output_stack_properties=osp,
    output_chunksize={d: args.chunk for d in "zyx"},
    backend=args.backend,
    output_zarr_url=args.out,
    batch_options={"batch_func": batch_func, "n_batch": max(args.workers * 8, 64)},
)
dt = time.time() - t0
res = dict(
    backend=args.backend,
    workers=args.workers,
    pool=args.pool,
    chunk=args.chunk,
    nvox=nvox,
    seconds=dt,
    mvox_per_s=nvox / dt / 1e6,
)
print("RESULT", json.dumps(res))
with open(args.out + ".json", "w") as fp:
    json.dump(res, fp)
