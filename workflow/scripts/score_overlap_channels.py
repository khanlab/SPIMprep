"""Score each channel on the tile overlaps and select the channel used for
registration (and, optionally, as the tissue mask for intensity gains).

For overlapping neighbours (stage positions; registration has not run yet) at a
few z positions, the overlap region is read from both tiles for all channels
(downsampled in y/x). Per channel and pair:
  - tissue fraction: pixels above the channel's Otsu threshold in both tiles
  - ncc: max normalised cross-correlation of the smoothed log images over a small
    shift search (stage positions can be off by tens of pixels)
Channel score = median ncc over pairs with enough tissue x fraction of pairs with
enough tissue. The best channel is selected, unless `selection` names a stain or
gives a channel index (override).

Output: json with the per-channel scores, the selected index and name, and the
per-pair values (for the QC report).
"""

import json
import multiprocessing as mp
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import zarr

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from lib import intensity_normalization as inorm  # noqa: E402

params = snakemake.params
opts = dict(params.opts or {})
selection = params.selection
stains = list(params.channels)
ds = int(opts.get("downsample", 4))
n_z = int(opts.get("n_z", 6))
max_shift_px = int(opts.get("max_shift_px", 32))
min_tissue_frac = float(opts.get("min_tissue_fraction", 0.2))

arr = zarr.open_array(snakemake.input.zarr, mode="r")
n_tiles, n_ch, nz, ny, nx = arr.shape
md = json.load(open(snakemake.input.metadata_json))
spacing = np.array(
    [md["physical_size_z"], md["physical_size_y"], md["physical_size_x"]], float
)
key_ch = md["channels"][0]  # tile offsets are the same for every channel
tiles = list(md["chunks"])
origins = np.array(
    [
        [
            -md["lookup_tile_offset_z"][f"tile-{t}_chan-{key_ch}_z-0000"],
            -md["lookup_tile_offset_y"][f"tile-{t}_chan-{key_ch}_z-0000"],
            md["lookup_tile_offset_x"][f"tile-{t}_chan-{key_ch}_z-0000"],
        ]
        for t in tiles
    ]
)
eye = [np.eye(4)] * n_tiles
boxes = inorm.tile_world_boxes(origins, spacing, (nz, ny, nx), eye)
overlaps = [
    (i, j, b)
    for i, j, b in inorm.pairwise_overlaps(boxes, np.array([0, 16, 16]) * spacing)
    if min((b[1] - b[0])[1] / spacing[1], (b[1] - b[0])[2] / spacing[2])
    < 0.5 * min(ny, nx)
]
z_samples = np.linspace(0.2 * nz, 0.8 * nz, n_z).astype(int)

# per-channel tissue thresholds (Otsu on downsampled planes)
from skimage.filters import threshold_otsu  # noqa: E402

rng = np.random.default_rng(0)
sample = np.stack(
    [
        arr[int(t), :, int(z), ::8, ::8]
        for t, z in zip(rng.integers(0, n_tiles, 48), rng.integers(0, nz, 48))
    ]
).astype(np.float32)
thr = [inorm.tissue_threshold(sample[:, c]) for c in range(n_ch)]

tasks = []
for p, (i, j, (lo, hi)) in enumerate(overlaps):
    si, ei = inorm.world_box_to_index_box(
        lo, hi, origins[i], spacing, eye[i], (nz, ny, nx)
    )
    sj, ej = inorm.world_box_to_index_box(
        lo, hi, origins[j], spacing, eye[j], (nz, ny, nx)
    )
    ext = np.minimum(ei - si, ej - sj)
    if np.any(ext[1:] < 16):
        continue
    for z in z_samples:
        tasks.append((p, int(z), i, j, si[1:], sj[1:], ext[1:]))

_W = {}


def score(task):
    from scipy import ndimage as ndi

    p, z, i, j, si, sj, ext = task
    if "arr" not in _W:
        _W["arr"] = zarr.open_array(snakemake.input.zarr, mode="r")
    a = _W["arr"]
    A = a[i, :, z, si[0] : si[0] + ext[0] : ds, si[1] : si[1] + ext[1] : ds].astype(
        np.float32
    )
    B = a[j, :, z, sj[0] : sj[0] + ext[0] : ds, sj[1] : sj[1] + ext[1] : ds].astype(
        np.float32
    )
    out = []
    for c in range(A.shape[0]):
        sa, sb = ndi.gaussian_filter(A[c], 1.5), ndi.gaussian_filter(B[c], 1.5)
        frac = float(((sa > thr[c]) & (sb > thr[c])).mean())
        ncc = np.nan
        if frac >= min_tissue_frac:
            ncc = inorm.best_shift_ncc(
                np.log1p(np.maximum(sa, 0)),
                np.log1p(np.maximum(sb, 0)),
                max_shift_px // ds,
            )[0]
        out.append((frac, ncc))
    return p, z, out


t0 = time.time()
with ProcessPoolExecutor(snakemake.threads, mp_context=mp.get_context("fork")) as ex:
    results = list(ex.map(score, tasks, chunksize=2))
print(f"scored {len(tasks)} overlap samples in {time.time() - t0:.0f}s", flush=True)

per_channel = {}
for c in range(n_ch):
    fr = np.array([o[c][0] for _, _, o in results])
    nc = np.array([o[c][1] for _, _, o in results])
    usable = np.isfinite(nc)
    med_ncc = float(np.median(nc[usable])) if usable.any() else 0.0
    coverage = float(usable.mean()) if len(nc) else 0.0
    per_channel[stains[c] if c < len(stains) else str(c)] = {
        "index": c,
        "otsu_threshold": thr[c],
        "median_tissue_fraction": float(np.median(fr)) if len(fr) else 0.0,
        "coverage": coverage,
        "median_ncc": med_ncc,
        "score": med_ncc * coverage,
    }

auto_idx = max(per_channel.values(), key=lambda v: v["score"])["index"]
if selection in (None, "", "auto"):
    sel_idx, mode = auto_idx, "auto"
elif isinstance(selection, int) or str(selection).isdigit():
    sel_idx, mode = int(selection), "override"
else:
    sel_idx, mode = stains.index(str(selection)), "override"

out = {
    "selection": mode,
    "selected_index": int(sel_idx),
    "selected_name": stains[sel_idx] if sel_idx < len(stains) else str(sel_idx),
    "auto_index": int(auto_idx),
    "channels": per_channel,
    "n_pairs": len(overlaps),
    "z_samples": [int(z) for z in z_samples],
    "pairs": [
        {
            "tile_a": int(tiles[overlaps[p][0]]),
            "tile_b": int(tiles[overlaps[p][1]]),
            "z": z,
            "tissue_fraction": [o[0] for o in res],
            "ncc": [None if not np.isfinite(o[1]) else o[1] for o in res],
        }
        for p, z, res in results
    ],
}
print(json.dumps({k: v for k, v in out.items() if k != "pairs"}, indent=1), flush=True)
with open(snakemake.output.json, "w") as fp:
    json.dump(out, fp, indent=1)
