"""Compare BaSiC flatfield fitting settings on raw Blaze tiles.

For each config: fit on a random training sample of z-planes (all tiles), then on
held-out planes measure
  - flatness: mean corrected tile image (over held-out planes and tiles); relative
    std of its x- and y-profiles, and the largest step in the x-profile
    (sharp features such as the light-sheet line at x~130 px)
  - seam mismatch: for neighbouring tiles (stage positions from SPIM.json) at the
    same z, |log(mean_a / mean_b)| of the corrected 80 px overlap strips
    (tissue pixels only); median and 90th percentile
  - fit time
Raw (uncorrected) values are reported as config "none".

usage: basic_eval.py RAW_ZARR SPIM_JSON CONFIGS_JSON OUT_PREFIX --channels 1 0
CONFIGS_JSON: list of {"name", "n_images", "downsample", "basic": {BaSiC kwargs},
                        "autotune": false, "autosegment_weight": false}
"""

import argparse
import csv
import json
import multiprocessing as mp
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import torch
import zarr
from basicpy import BaSiC
from skimage.measure import block_reduce

ap = argparse.ArgumentParser()
ap.add_argument("raw_zarr")
ap.add_argument("spim_json")
ap.add_argument("configs")
ap.add_argument("out_prefix")
ap.add_argument("--channels", type=int, nargs="+", default=[1])
ap.add_argument("--n-train-max", type=int, default=20000)
ap.add_argument(
    "--n-eval-z", type=int, default=24, help="held-out z planes (all tiles each)"
)
ap.add_argument("--workers", type=int, default=32)
ap.add_argument(
    "--affines",
    help="registration affines (npz, tile_<i> 4x4 in physical units, as written by "
    "mvstitcher_registration): align overlaps with registered instead of stage "
    "positions, and write per-pair signed seam ratios to OUT_PREFIX_pairs.csv",
)
ap.add_argument(
    "--zero-pad-bug",
    action="store_true",
    help="reproduce the old block_reduce zero padding of non-divisible tile edges",
)
a = ap.parse_args()

device = "cuda" if torch.cuda.is_available() else "cpu"
arr = zarr.open_array(a.raw_zarr, mode="r")
n_tiles, n_ch, n_z, n_y, n_x = arr.shape
md = json.load(open(a.spim_json))
vx, vy = float(md["physical_size_x"]), float(md["physical_size_y"])
ch0 = md["channels"][0]
tiles = sorted({int(k.split("_")[0].split("-")[1]) for k in md["lookup_tile_offset_x"]})
tx = np.array(
    [md["lookup_tile_offset_x"][f"tile-{t}_chan-{ch0}_z-0000"] for t in tiles]
)
ty = -np.array(
    [md["lookup_tile_offset_y"][f"tile-{t}_chan-{ch0}_z-0000"] for t in tiles]
)
x0 = np.round((tx - tx.min()) / vx).astype(int)
y0 = np.round((ty - ty.min()) / vy).astype(int)
cols, rows = np.unique(x0), np.unique(y0)
pos = {t: (y0[i], x0[i]) for i, t in enumerate(tiles)}
by_pos = {v: k for k, v in pos.items()}
pairs = []  # (tile_a, tile_b, axis, overlap px)
for t, (yy, xx) in pos.items():
    nxt = cols[cols > xx]
    if len(nxt) and (yy, nxt[0]) in by_pos:
        pairs.append((t, by_pos[(yy, nxt[0])], "x", xx + n_x - nxt[0]))
    nxt = rows[rows > yy]
    if len(nxt) and (nxt[0], xx) in by_pos:
        pairs.append((t, by_pos[(nxt[0], xx)], "y", yy + n_y - nxt[0]))
print(f"{n_tiles} tiles, {len(pairs)} neighbour pairs, device {device}", flush=True)

# registered relative offsets (pixels) of tile b with respect to tile a
reg_offsets = {}
if a.affines:
    aff = np.load(a.affines)
    vz = float(md["physical_size_z"])
    for ta, tb, axis, ov in pairs:
        d = (aff[f"tile_{tb}"][:3, 3] - aff[f"tile_{ta}"][:3, 3]) / np.array(
            [vz, vy, vx]
        )
        oy = int(round(pos[tb][0] - pos[ta][0] + d[1]))
        ox = int(round(pos[tb][1] - pos[ta][1] + d[2]))
        reg_offsets[(ta, tb)] = (oy, ox, float(d[0]))
    shifts = np.array([v[:2] for v in reg_offsets.values()]) - np.array(
        [(pos[tb][0] - pos[ta][0], pos[tb][1] - pos[ta][1]) for ta, tb, _, _ in pairs]
    )
    print(
        f"registered vs stage offsets (px): median |dy| {np.median(np.abs(shifts[:, 0])):.1f}, "
        f"|dx| {np.median(np.abs(shifts[:, 1])):.1f}",
        flush=True,
    )
row_index = {r: i for i, r in enumerate(rows)}
col_index = {c: i for i, c in enumerate(cols)}
pair_rows = []  # per-pair signed seam ratios (registered alignment)

rng = np.random.default_rng(0)
eval_z = np.sort(
    rng.choice(np.arange(n_z // 10, n_z - n_z // 10), a.n_eval_z, replace=False)
)
train_pool = [
    (t, z) for t in range(n_tiles) for z in range(n_z) if z not in set(eval_z)
]
train_idx = [
    train_pool[i]
    for i in sorted(rng.choice(len(train_pool), a.n_train_max, replace=False))
]

_C = {}


def load(args):
    t, z, c, f, zero_pad = args
    if "arr" not in _C:
        _C["arr"] = zarr.open_array(a.raw_zarr, mode="r")
    im = _C["arr"][t, c, z].astype(np.float32)
    if f == 1:
        return im
    if zero_pad:
        return block_reduce(im, (f, f), np.mean)
    return block_reduce(im, (f, f), np.nanmean, cval=np.nan)


pool = ProcessPoolExecutor(a.workers, mp_context=mp.get_context("fork"))


def load_many(idx, c, f, zero_pad=False):
    return np.stack(
        list(pool.map(load, [(t, z, c, f, zero_pad) for t, z in idx], chunksize=8))
    )


def evaluate_registered(corr, raw, label, c, thr):
    """Signed log(a/b) of smoothed, registered overlaps, over pixels that are
    tissue in both tiles (mask from the raw images, so every config is scored on
    the same pixels)."""
    from scipy import ndimage as ndi

    out = {"x": [], "y": []}
    for zi in range(corr.shape[0]):
        for ta, tb, axis, _ in pairs:
            oy, ox, dz = reg_offsets[(ta, tb)]
            r0, r1 = max(0, oy), min(n_y, oy + n_y)
            c0, c1 = max(0, ox), min(n_x, ox + n_x)
            if r1 - r0 < 16 or c1 - c0 < 16:
                continue
            ia, ib = tiles.index(ta), tiles.index(tb)
            sa = ndi.gaussian_filter(corr[zi, ia, r0:r1, c0:c1], 3)
            sb = ndi.gaussian_filter(
                corr[zi, ib, r0 - oy : r1 - oy, c0 - ox : c1 - ox], 3
            )
            ra = ndi.gaussian_filter(raw[zi, ia, r0:r1, c0:c1], 3)
            rb = ndi.gaussian_filter(
                raw[zi, ib, r0 - oy : r1 - oy, c0 - ox : c1 - ox], 3
            )
            m = (ra > thr) & (rb > thr) & (sa > 0) & (sb > 0)
            m[:4] = m[-4:] = False
            m[:, :4] = m[:, -4:] = False
            if m.sum() < 200:
                continue
            lr = float(np.median(np.log(sa[m] / sb[m])))
            out[axis].append(lr)
            pair_rows.append(
                dict(
                    channel=c,
                    config=label,
                    z=int(eval_z[zi]),
                    tile_a=ta,
                    tile_b=tb,
                    axis=axis,
                    row_a=row_index[pos[ta][0]],
                    col_a=col_index[pos[ta][1]],
                    row_b=row_index[pos[tb][0]],
                    col_b=col_index[pos[tb][1]],
                    overlap_px=(r1 - r0) if axis == "y" else (c1 - c0),
                    dz_px=round(dz, 2),
                    n_px=int(m.sum()),
                    signed_logratio=lr,
                )
            )
    res = {}
    for ax_name, v in out.items():
        v = np.abs(np.array(v))
        res[f"reg_{ax_name}_n"] = int(v.size)
        res[f"reg_{ax_name}_median"] = float(np.median(v)) if v.size else np.nan
        res[f"reg_{ax_name}_p90"] = float(np.percentile(v, 90)) if v.size else np.nan
    return res


def evaluate(eval_imgs, flat, dark, label="", c=0, thr=None):
    """eval_imgs: (n_eval_z, n_tiles, Y, X) full resolution."""
    corr = (eval_imgs - dark) / flat
    mean_img = corr.mean(axis=(0, 1))
    xp, yp = mean_img.mean(0), mean_img.mean(1)
    m = 8  # ignore a few edge pixels
    res = {
        "flat_x_rel_std": float(xp[m:-m].std() / xp[m:-m].mean()),
        "flat_y_rel_std": float(yp[m:-m].std() / yp[m:-m].mean()),
        "x_profile_max_step": float(np.abs(np.diff(xp[m:-m])).max() / xp[m:-m].mean()),
    }
    thr = np.percentile(corr, 60)
    d, axes = [], []
    for zi in range(corr.shape[0]):
        for ta, tb, axis, ov in pairs:
            ia, ib = tiles.index(ta), tiles.index(tb)
            if axis == "x":
                sa, sb = corr[zi, ia, :, n_x - ov :], corr[zi, ib, :, :ov]
            else:
                sa, sb = corr[zi, ia, n_y - ov :, :], corr[zi, ib, :ov, :]
            fa, fb = sa > thr, sb > thr
            if fa.mean() < 0.3 or fb.mean() < 0.3:
                continue
            d.append(abs(np.log(sa[fa].mean() / sb[fb].mean())))
            axes.append(axis)
    d, axes = np.array(d), np.array(axes)
    for ax_name in ("x", "y"):
        dd = d[axes == ax_name]
        res[f"seam_{ax_name}_n"] = int(dd.size)
        res[f"seam_{ax_name}_median"] = float(np.median(dd)) if dd.size else np.nan
        res[f"seam_{ax_name}_p90"] = float(np.percentile(dd, 90)) if dd.size else np.nan
    if reg_offsets:
        res.update(evaluate_registered(corr, eval_imgs, label, c, thr))
    res.update(
        seam_n=int(d.size),
        seam_logratio_median=float(np.median(d)) if d.size else np.nan,
        seam_logratio_p90=float(np.percentile(d, 90)) if d.size else np.nan,
    )
    return res, xp


def tile_groups(mode):
    """Map tile -> group id. mode: 'row' (tile row = position along the light-sheet
    / long tile axis), 'col', or 'colblock:N' / 'rowblock:N' (blocks of N)."""
    kind, _, nblk = mode.partition(":")
    nblk = int(nblk) if nblk else 1
    g = {}
    for t in tiles:
        r, cc = row_index[pos[t][0]], col_index[pos[t][1]]
        g[t] = (r if kind.startswith("row") else cc) // nblk
    return g


def fit_one(imgs, cfg, kw):
    """Fit one BaSiC model; return full-size flatfield, darkfield, smoothness."""
    from skimage.transform import resize

    b = BaSiC(device=cfg.get("device", device), **kw)
    weight = None
    if cfg.get("tissue_weight"):
        from scipy import ndimage as ndi
        from skimage.filters import threshold_otsu

        sm = ndi.gaussian_filter(imgs, (0, 2, 2))
        weight = (sm > threshold_otsu(sm[:, ::4, ::4])).astype(np.float32)
    b.fit(imgs, fitting_weight=weight)
    flat = b.flatfield.astype(np.float32)
    dark = (
        b.darkfield.astype(np.float32)
        if kw.get("get_darkfield")
        else np.zeros_like(flat)
    )
    if not np.all(np.isfinite(flat)):
        raise RuntimeError("non-finite flatfield")
    if flat.shape != (n_y, n_x):
        flat = resize(flat, (n_y, n_x), order=1, preserve_range=True).astype(np.float32)
        dark = resize(dark, (n_y, n_x), order=1, preserve_range=True).astype(np.float32)
    return flat, dark, float(getattr(b, "_smoothness_flatfield", np.nan))


configs = json.load(open(a.configs))
fields = [
    "channel",
    "name",
    "n_images",
    "downsample",
    "basic",
    "fit_s",
    "smoothness_used",
    "flat_x_rel_std",
    "flat_y_rel_std",
    "x_profile_max_step",
    "seam_n",
    "seam_logratio_median",
    "seam_logratio_p90",
    "seam_x_n",
    "seam_x_median",
    "seam_x_p90",
    "seam_y_n",
    "seam_y_median",
    "seam_y_p90",
    "reg_x_n",
    "reg_x_median",
    "reg_x_p90",
    "reg_y_n",
    "reg_y_median",
    "reg_y_p90",
    "flatfield_range",
    "error",
]
out = open(a.out_prefix + "_results.csv", "w", newline="")
w = csv.DictWriter(out, fieldnames=fields)
w.writeheader()
profiles = {}
for c in a.channels:
    t0 = time.time()
    eval_imgs = np.stack(
        [load_many([(t, z) for t in range(n_tiles)], c, 1) for z in eval_z]
    )
    print(
        f"channel {c}: loaded eval planes {eval_imgs.shape} in {time.time() - t0:.0f}s",
        flush=True,
    )
    from skimage.filters import threshold_otsu

    # tissue / background threshold for this channel (raw intensities)
    thr = float(threshold_otsu(eval_imgs[:, :, ::8, ::8]))
    print(f"channel {c}: tissue threshold (Otsu) {thr:.0f}", flush=True)
    r, xp = evaluate(eval_imgs, np.ones((n_y, n_x), np.float32), 0.0, "none", c, thr)
    w.writerow(dict(channel=c, name="none", **r))
    out.flush()
    profiles[(c, "none")] = xp
    print(c, "none", r, flush=True)
    cache = {}
    for cfg in configs:
        n, f = int(cfg["n_images"]), int(cfg.get("downsample", 4))
        zp = bool(cfg.get("zero_pad_bug", a.zero_pad_bug))
        key = (n, f, zp)
        if key not in cache:
            cache = {key: load_many(train_idx[:n], c, f, zp)}
        imgs = cache[key]
        kw = dict(cfg.get("basic", {}))
        row = dict(
            channel=c, name=cfg["name"], n_images=n, downsample=f, basic=json.dumps(kw)
        )
        if cfg.get("group_by"):
            try:
                t0 = time.time()
                groups = tile_groups(cfg["group_by"])
                flat = np.ones((n_tiles, n_y, n_x), np.float32)
                dark = np.zeros((n_tiles, n_y, n_x), np.float32)
                sms = []
                for gid in sorted(set(groups.values())):
                    members = {t for t, gg in groups.items() if gg == gid}
                    idx = [(t, z) for t, z in train_idx if tiles[t] in members][:n]
                    gimgs = load_many(idx, c, f, zp)
                    fl, dk, sm = fit_one(gimgs, cfg, kw)
                    sms.append(sm)
                    for t in members:
                        flat[tiles.index(t)], dark[tiles.index(t)] = fl, dk
                    print(
                        f"  group {gid}: {len(members)} tiles, {len(idx)} planes, "
                        f"flatfield {fl.min():.3f}-{fl.max():.3f}",
                        flush=True,
                    )
                row["fit_s"] = round(time.time() - t0, 1)
                row["smoothness_used"] = float(np.mean(sms))
                row["flatfield_range"] = f"{flat.min():.3f}-{flat.max():.3f}"
                r, xp = evaluate(eval_imgs, flat, dark, cfg["name"], c, thr)
                row.update(r)
                profiles[(c, cfg["name"])] = xp
                np.savez_compressed(
                    f"{a.out_prefix}_model_c{c}_{cfg['name']}.npz",
                    flatfield=flat[:: max(1, n_tiles // 8)],
                    darkfield=dark[:: max(1, n_tiles // 8)],
                )
            except Exception as e:
                row["error"] = f"{type(e).__name__}: {e}"[:200]
            print(c, row, flush=True)
            w.writerow(row)
            out.flush()
            continue
        try:
            t0 = time.time()
            b = BaSiC(device=cfg.get("device", device), **kw)
            weight = None
            if cfg.get("tissue_weight"):
                # tissue mask per image: smoothed plane above the Otsu threshold
                from scipy import ndimage as ndi
                from skimage.filters import threshold_otsu

                sm = ndi.gaussian_filter(imgs, (0, 2, 2))
                weight = (sm > threshold_otsu(sm[:, ::4, ::4])).astype(np.float32)
                print(f"tissue weight: {weight.mean():.2f} of pixels", flush=True)
            elif cfg.get("autosegment_weight"):
                # tissue mask per image (Otsu-like: above the 60th percentile of the sample)
                weight = (imgs > np.percentile(imgs, 60)).astype(np.float32)
            if cfg.get("autotune") == "hillclimbing":
                b.autotune_hillclimbing(
                    torch.from_numpy(imgs).to(device),
                    fitting_weight=weight,
                    early_stop=True,
                    n_iter=cfg.get("autotune_n_iter", 50),
                    random_state=0,
                )
            elif cfg.get("autotune"):
                b.autotune(imgs, fitting_weight=weight)
            b.fit(imgs, fitting_weight=weight)
            row["fit_s"] = round(time.time() - t0, 1)
            row["smoothness_used"] = float(getattr(b, "_smoothness_flatfield", np.nan))
            flat = b.flatfield.astype(np.float32)
            dark = (
                b.darkfield.astype(np.float32)
                if kw.get("get_darkfield")
                else np.zeros_like(flat)
            )
            if not np.all(np.isfinite(flat)):
                raise RuntimeError("non-finite flatfield")
            # model is at the fit resolution: upsample to full tile size like apply does
            if flat.shape != (n_y, n_x):
                from skimage.transform import resize

                flat = resize(flat, (n_y, n_x), order=1, preserve_range=True).astype(
                    np.float32
                )
                dark = resize(dark, (n_y, n_x), order=1, preserve_range=True).astype(
                    np.float32
                )
            row["flatfield_range"] = f"{flat.min():.3f}-{flat.max():.3f}"
            r, xp = evaluate(eval_imgs, flat, dark, cfg["name"], c, thr)
            row.update(r)
            profiles[(c, cfg["name"])] = xp
            np.savez_compressed(
                f"{a.out_prefix}_model_c{c}_{cfg['name']}.npz",
                flatfield=flat,
                darkfield=dark,
            )
        except Exception as e:
            row["error"] = f"{type(e).__name__}: {e}"[:200]
        print(c, row, flush=True)
        w.writerow(row)
        out.flush()
out.close()
if pair_rows:
    with open(a.out_prefix + "_pairs.csv", "w", newline="") as fp:
        pw = csv.DictWriter(fp, fieldnames=list(pair_rows[0].keys()))
        pw.writeheader()
        pw.writerows(pair_rows)
np.savez_compressed(
    a.out_prefix + "_xprofiles.npz",
    **{f"c{c}_{n}": v for (c, n), v in profiles.items()},
)
print("done")
