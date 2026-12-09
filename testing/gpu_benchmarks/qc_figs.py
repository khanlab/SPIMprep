"""QC figures: flatfield profiles, raw vs corrected tile, fused slice."""

import glob
import json
import sys

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import zarr

W = "/tmp/work/run/work/sub-as316f1/micr"
B = "/tmp/work/run/bids/sub-as316f1/micr"
OUT = "/tmp/work/run/qc"
import os

os.makedirs(OUT, exist_ok=True)
stains = ["Abeta", "CD31", "Iba1"]

# 1) flatfield / darkfield profiles
fig, axs = plt.subplots(2, 3, figsize=(9, 10))
for i, s in enumerate(stains):
    p = np.load(
        f"{W}/sub-as316f1_sample-brain_acq-blaze4x_stain-{s}_basicmodel/profiles.npz"
    )
    im = axs[0, i].imshow(p["flatfield"], aspect="auto")
    axs[0, i].set_title(f"{s} flatfield")
    plt.colorbar(im, ax=axs[0, i])
    im = axs[1, i].imshow(p["darkfield"], aspect="auto")
    axs[1, i].set_title(f"{s} darkfield")
    plt.colorbar(im, ax=axs[1, i])
plt.tight_layout()
plt.savefig(f"{OUT}/basic_profiles.png", dpi=80)

# 2) raw vs corrected: y-profile averaged over all tiles at mid z
raw = zarr.open_array(
    f"{W}/sub-as316f1_sample-brain_acq-blaze4x_desc-raw_SPIM.zarr", mode="r"
)
cor = zarr.open_array(
    f"{W}/sub-as316f1_sample-brain_acq-blaze4x_desc-flatcorr_SPIM.zarr", mode="r"
)
z = raw.shape[2] // 2
fig, axs = plt.subplots(2, 3, figsize=(12, 7))
for c, s in enumerate(stains):
    r = np.stack([raw[t, c, z] for t in range(raw.shape[0])]).astype(float)
    k = np.stack([cor[t, c, z] for t in range(cor.shape[0])]).astype(float)
    axs[0, c].plot(r.mean(axis=(0, 2)), label="raw")
    axs[0, c].plot(k.mean(axis=(0, 2)), label="corrected")
    axs[0, c].set_title(f"{s}: mean along tile Y (z={z})")
    axs[0, c].legend()
    axs[1, c].plot(r.mean(axis=(0, 1)), label="raw")
    axs[1, c].plot(k.mean(axis=(0, 1)), label="corrected")
    axs[1, c].set_title(f"{s}: mean along tile X")
plt.tight_layout()
plt.savefig(f"{OUT}/flatfield_profiles_raw_vs_corr.png", dpi=80)

# 3) fused: a coronal-ish z slice from a downsampled level, all channels
fz = sorted(glob.glob(f"{B}/*SPIM.ome.zarr"))
if fz:
    g = zarr.open_group(fz[0], mode="r")
    lvl = sorted([k for k in g.array_keys()], key=int)
    l = lvl[min(2, len(lvl) - 1)]
    a = g[l]
    print("fused level", l, a.shape)
    zi = a.shape[-3] // 2
    fig, axs = plt.subplots(1, a.shape[1], figsize=(5 * a.shape[1], 12))
    for c in range(a.shape[1]):
        sl = np.asarray(a[0, c, zi]).astype(float)
        vmax = np.percentile(sl, 99.5)
        axs[c].imshow(sl, cmap="gray", vmax=vmax)
        axs[c].set_title(f"fused {stains[c]} level {l} z={zi}")
    plt.tight_layout()
    plt.savefig(f"{OUT}/fused_slice.png", dpi=80)
print("done")
