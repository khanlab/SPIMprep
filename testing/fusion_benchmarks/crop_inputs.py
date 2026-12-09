"""Save a z-slab of the flatfield-corrected tiles (one channel) + metadata +
registration affines as a self-contained fusion benchmark input.

usage: crop_inputs.py flatcorr.zarr SPIM.json affines.npz out_dir
           [--channel 1 --z0 1024 --nz 256]
"""

import argparse
import json
import os
import shutil

import numpy as np
import zarr

ap = argparse.ArgumentParser()
ap.add_argument("zarr")
ap.add_argument("metadata")
ap.add_argument("affines")
ap.add_argument("out")
ap.add_argument("--channel", type=int, default=1)
ap.add_argument("--z0", type=int, default=1024)
ap.add_argument("--nz", type=int, default=256)
a = ap.parse_args()

os.makedirs(a.out, exist_ok=True)
src = zarr.open_array(a.zarr, mode="r")
n_tiles, n_ch, nz, ny, nx = src.shape
z1 = min(a.z0 + a.nz, nz)
dst = zarr.open_array(
    os.path.join(a.out, "flatcorr.zarr"),
    mode="w",
    shape=(n_tiles, 1, z1 - a.z0, ny, nx),
    chunks=src.chunks,
    dtype=src.dtype,
    zarr_format=src.metadata.zarr_format,
)
for t in range(n_tiles):
    dst[t, 0] = src[t, a.channel, a.z0 : z1]
    print(f"tile {t + 1}/{n_tiles}", flush=True)

md = json.load(open(a.metadata))
vz = float(md["physical_size_z"])
# fusion uses translation z = -offset_z: shift tiles so the slab starts at z0
for k in md["lookup_tile_offset_z"]:
    md["lookup_tile_offset_z"][k] = md["lookup_tile_offset_z"][k] - a.z0 * vz
md.pop("ome_full_metadata", None)
md["benchmark_crop"] = {"channel": a.channel, "z0": a.z0, "z1": z1, "source": a.zarr}
json.dump(md, open(os.path.join(a.out, "SPIM.json"), "w"), indent=1)
shutil.copy(a.affines, os.path.join(a.out, "affines.npz"))
print("done", dst.shape, dst.chunks)
