"""Estimate per-tile intensity gains from registered tile overlaps.

For every pair of overlapping tiles and every z chunk, the overlap region is read
from both tiles (every `z_step`-th plane, `downsample` in y/x), smoothed, masked
to pixels that are tissue in both tiles, and the median log intensity ratio is
taken per channel. Log gains are then solved by least squares over all pairs
(lib/intensity_normalization.py), per tile and channel (mode "tile") or per tile,
channel and z chunk, smoothed along z (mode "tile_z").

Outputs: gains npz (log_gains [tile, channel, z_bin], z_bin_centers_index, ...)
and a QC json (pairwise mismatch before/after).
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
opts = dict(params.opts)
mode = opts.get("mode", "tile")
z_step = int(opts.get("z_step", 8))
ds = int(opts.get("downsample", 4))
sigma = float(opts.get("sigma", 2.0))
min_overlap_px = int(opts.get("min_overlap_px", 16))
max_abs_log_gain = float(opts.get("max_abs_log_gain", 0.7))  # ~ x2
z_smooth_bins = float(opts.get("z_smooth_bins", 1.0))
ridge = float(opts.get("ridge", 0.05))

arr = zarr.open_array(snakemake.input.zarr, mode="r")
n_tiles, n_ch, n_z, n_y, n_x = arr.shape
# z bins: at least z_bin planes (the raw zarr is chunked one plane per chunk,
# which gave one-plane bins and no measurements); a multiple of the chunk size
zc = int(arr.chunks[2])
zc = zc * max(1, -(-int(opts.get("z_bin", 256)) // zc))
md = json.load(open(snakemake.input.metadata_json))
aff = np.load(snakemake.input.affines)
key_ch = md["channels"][0]  # tile offsets are the same for every channel
spacing = np.array(
    [md["physical_size_z"], md["physical_size_y"], md["physical_size_x"]], float
)
tiles = list(md["chunks"])
origins, affines = [], []
for t in tiles:
    k = f"tile-{t}_chan-{key_ch}_z-0000"
    # same convention as mvstitcher_fusion.py
    origins.append(
        [
            -md["lookup_tile_offset_z"][k],
            -md["lookup_tile_offset_y"][k],
            md["lookup_tile_offset_x"][k],
        ]
    )
    affines.append(aff[f"tile_{t}"])
origins = np.array(origins, float)

boxes = inorm.tile_world_boxes(origins, spacing, (n_z, n_y, n_x), affines)
min_size = np.array([zc, min_overlap_px, min_overlap_px]) * spacing
overlaps = inorm.pairwise_overlaps(boxes, min_size * np.array([0, 1, 1]))
# keep face neighbours only (overlap thin in exactly one of y/x)
overlaps = [
    (i, j, b)
    for i, j, b in overlaps
    if min((b[1] - b[0])[1] / spacing[1], (b[1] - b[0])[2] / spacing[2])
    < 0.5 * min(n_y, n_x)
]
print(f"{n_tiles} tiles, {len(overlaps)} overlapping pairs", flush=True)

# tissue threshold per channel (Otsu on a sample of downsampled planes)

rng = np.random.default_rng(0)
sample = [
    arr[int(t), :, int(z), ::8, ::8]
    for t, z in zip(rng.integers(0, n_tiles, 64), rng.integers(0, n_z, 64))
]
sample = np.stack(sample).astype(np.float32)  # (64, c, y, x)
# tissue mask shared by all channels: "union" (tissue in any channel, each above
# its own log-Otsu threshold) or "selected" (the channel chosen by
# score_overlap_channels, also used for registration)
mask_mode = opts.get("mask", "union")
if mask_mode == "selected":
    mask_ch = int(json.load(open(snakemake.input.channel_json))["selected_index"])
    thr = inorm.tissue_threshold(sample[:, mask_ch])
else:
    mask_ch = "union"
    thr = [inorm.tissue_threshold(sample[:, c]) for c in range(n_ch)]
print(f"tissue mask: {mask_ch}, thresholds {thr}", flush=True)

# tasks: (pair index, z chunk)
z_bins = list(range(0, n_z, zc))
tasks = []
for p, (i, j, (lo, hi)) in enumerate(overlaps):
    si, ei = inorm.world_box_to_index_box(
        lo, hi, origins[i], spacing, affines[i], (n_z, n_y, n_x)
    )
    sj, ej = inorm.world_box_to_index_box(
        lo, hi, origins[j], spacing, affines[j], (n_z, n_y, n_x)
    )
    # common extent (rounding can differ by a pixel)
    ext = np.minimum(ei - si, ej - sj)
    if np.any(ext[1:] < min_overlap_px):
        continue
    for b, z0 in enumerate(z_bins):
        # z range of this chunk in tile i, mapped to tile j by the same offset
        za0, za1 = max(si[0], z0), min(si[0] + ext[0], z0 + zc)
        if za1 - za0 < z_step:
            continue
        dz = sj[0] - si[0]
        tasks.append((p, b, i, j, za0, za1, dz, si[1:], sj[1:], ext[1:]))
print(f"{len(tasks)} pair x z-chunk tasks", flush=True)

_W = {}


def measure(task):
    p, b, i, j, za0, za1, dz, si, sj, ext = task
    if "arr" not in _W:
        _W["arr"] = zarr.open_array(snakemake.input.zarr, mode="r")
    a = _W["arr"]
    ya, xa = si
    yb, xb = sj
    ey, ex = ext
    A = a[i, :, za0:za1:z_step, ya : ya + ey : ds, xa : xa + ex : ds]
    B = a[j, :, za0 + dz : za1 + dz : z_step, yb : yb + ey : ds, xb : xb + ex : ds]
    n = min(A.shape[1], B.shape[1])
    out = inorm.overlap_log_ratios(A[:, :n], B[:, :n], mask_ch, thr, sigma=sigma)
    return p, b, out


t0 = time.time()
with ProcessPoolExecutor(snakemake.threads, mp_context=mp.get_context("fork")) as ex:
    results = list(ex.map(measure, tasks, chunksize=4))
print(f"measured overlaps in {time.time() - t0:.0f}s", flush=True)

n_pairs, n_bins = len(overlaps), len(z_bins)
R = np.full((n_ch, n_pairs, n_bins), np.nan)
W = np.zeros((n_ch, n_pairs, n_bins))
for p, b, out in results:
    for c, (lr, npx) in enumerate(out):
        R[c, p, b], W[c, p, b] = lr, npx
pairs = [(i, j) for i, j, _ in overlaps]

log_gains = np.zeros((n_tiles, n_ch, n_bins))
qc = {
    "mode": mode,
    "mask": str(mask_ch),
    "n_pairs": n_pairs,
    "n_z_bins": n_bins,
    "channels": {},
    "tiles": [int(t) for t in tiles],
    "pairs": [[int(tiles[i]), int(tiles[j])] for i, j in pairs],
}
for c in range(n_ch):
    # pair ratio over all z: weighted mean of the z-chunk medians
    wsum = W[c].sum(1)
    r_all = np.where(wsum > 0, np.nansum(R[c] * W[c], 1) / np.maximum(wsum, 1), np.nan)
    g_tile, res_tile, w_robust = inorm.solve_gains_robust(
        n_tiles, pairs, r_all, np.sqrt(wsum), ridge=ridge
    )
    if mode == "tile_z":
        # per z chunk: solve corrections to the tile gains from the residual
        # ratios, then smooth them along z (measured chunks only)
        delta = np.zeros((n_tiles, n_bins))
        valid = np.zeros((n_tiles, n_bins), bool)
        ia = np.array([i for i, _ in pairs])
        ja = np.array([j for _, j in pairs])
        for b in range(n_bins):
            rb = R[c, :, b] - (g_tile[ia] - g_tile[ja])
            d_b, _ = inorm.solve_gains(
                n_tiles, pairs, rb, np.sqrt(W[c, :, b]), ridge=ridge
            )
            meas = np.isfinite(rb)
            for k in set(ia[meas]) | set(ja[meas]):
                delta[k, b], valid[k, b] = d_b[k], True
        d_s = inorm.smooth_along_axis(delta, valid, z_smooth_bins)
        log_gains[:, c, :] = g_tile[:, None] + np.nan_to_num(d_s)
    else:
        log_gains[:, c, :] = g_tile[:, None]
    log_gains[:, c, :] = np.clip(
        log_gains[:, c, :], -max_abs_log_gain, max_abs_log_gain
    )
    # residual mismatch after correction, per z chunk pair measurement
    corr = R[c] - (
        log_gains[[i for i, _ in pairs], c, :] - log_gains[[j for _, j in pairs], c, :]
    )
    ok = np.isfinite(R[c])
    name = md["channels"][c] if c < len(md["channels"]) else str(c)
    qc["channels"][str(params.channels[c]) if c < len(params.channels) else name] = {
        "n_measurements": int(ok.sum()),
        "median_abs_log_ratio_before": (
            float(np.median(np.abs(R[c][ok]))) if ok.any() else None
        ),
        "median_abs_log_ratio_after": (
            float(np.median(np.abs(corr[ok]))) if ok.any() else None
        ),
        "p90_abs_log_ratio_before": (
            float(np.percentile(np.abs(R[c][ok]), 90)) if ok.any() else None
        ),
        "p90_abs_log_ratio_after": (
            float(np.percentile(np.abs(corr[ok]), 90)) if ok.any() else None
        ),
        "gain_range": [
            float(np.exp(log_gains[:, c].min())),
            float(np.exp(log_gains[:, c].max())),
        ],
        # for the QC report: per-tile gain (mean over z bins) and per-pair log
        # ratio before / after correction (pooled over z, nan = not measured)
        "tile_gain": [float(v) for v in np.exp(log_gains[:, c].mean(1))],
        "pair_log_ratio_before": [
            None if not np.isfinite(v) else float(v) for v in r_all
        ],
        "pair_log_ratio_after": [
            None if not np.isfinite(v) else float(v - (g_tile[i] - g_tile[j]))
            for v, (i, j) in zip(r_all, pairs)
        ],
        "pair_robust_weight": [float(v) for v in w_robust],
    }
    print(c, qc["channels"], flush=True)

np.savez(
    snakemake.output.gains,
    log_gains=log_gains,
    tiles=np.array(tiles),
    z_bin_starts=np.array(z_bins),
    z_bin_size=zc,
    mode=mode,
)
with open(snakemake.output.qc, "w") as fp:
    json.dump(qc, fp, indent=1)
