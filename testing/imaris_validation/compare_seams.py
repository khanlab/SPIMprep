"""Compare tile seams of our stitched .ims with a reference stitched .ims.

Uses the nominal tile layout from our SPIM.json (stage offsets) at full
resolution (level 0):

1. Tile placement: for every tile, the 3D shift between ours and the reference
   in the tile centre (outside overlaps), by phase correlation. If both
   pipelines placed the tiles the same way, every tile has the same (global)
   shift; differences between neighbouring tiles are the disagreement in
   relative tile placement (um).
2. Seam sharpness: in each image separately, high-frequency energy in the
   overlap band of each seam relative to the single-tile flanks on both sides
   (misregistered tiles blur/double content when blended -> ratio < 1).
3. Intensity step across each seam (log-ratio of the two flanks).

Usage:
  compare_seams.py ours.ims ref.ims ours_SPIM.json out_prefix
      [--channel-ours 1 --channel-ref 1 --global-shift-zyx 0 0 32 --nz 3]
--global-shift-zyx: approximate ref = ours shifted by this (level-0 voxels),
e.g. 8x the level-3 shift from compare_stitching.py.
"""

import argparse
import csv
import json

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

s = lambda v: b"".join(v).decode()


def open_level0(path, c):
    f = h5py.File(path, "r")
    g = f[f"DataSet/ResolutionLevel 0/TimePoint 0/Channel {c}"]
    size = tuple(int(s(g.attrs[k])) for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX"))
    return g["Data"], size


def read(d, size, z0, z1, y0, y1, x0, x1):
    """Read a box, zero-filled outside the image."""
    out = np.zeros((z1 - z0, y1 - y0, x1 - x0), dtype=np.float32)
    sz = [max(0, a) for a in (z0, y0, x0)]
    ez = [min(b, n) for b, n in zip((z1, y1, x1), size)]
    if any(e <= b for b, e in zip(sz, ez)):
        return out
    out[sz[0] - z0 : ez[0] - z0, sz[1] - y0 : ez[1] - y0, sz[2] - x0 : ez[2] - x0] = d[
        sz[0] : ez[0], sz[1] : ez[1], sz[2] : ez[2]
    ]
    return out


def norm(a):
    a = np.log1p(a)
    return (a - a.mean()) / (a.std() + 1e-6)


def phase_shift(a, b):
    """Shift d such that a[x] ~ b[x - d] (subvoxel by parabolic fit)."""
    win = [np.hanning(n) for n in a.shape]
    w = win[0][:, None, None] * win[1][None, :, None] * win[2][None, None, :]
    A = np.fft.fftn(norm(a) * w)
    B = np.fft.fftn(norm(b) * w)
    R = A * np.conj(B)
    R /= np.abs(R) + 1e-9
    r = np.fft.ifftn(R).real
    i = np.unravel_index(np.argmax(r), r.shape)
    d = []
    for ax, (ii, n) in enumerate(zip(i, r.shape)):
        im = list(i)
        ip = list(i)
        im[ax] = (ii - 1) % n
        ip[ax] = (ii + 1) % n
        y0, y1, y2 = r[tuple(im)], r[i], r[tuple(ip)]
        den = y0 - 2 * y1 + y2
        frac = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        v = ii + frac
        d.append(v if v < n / 2 else v - n)
    return np.array(d), float(r[i])


def hf_energy(plane, fg):
    """Mean squared Laplacian of log intensity over foreground pixels."""
    lap = ndi.laplace(np.log1p(plane.astype(np.float32)))
    return float((lap[fg] ** 2).mean()) if fg.any() else np.nan


def main():
    p = argparse.ArgumentParser()
    p.add_argument("ours")
    p.add_argument("ref")
    p.add_argument("meta_json")
    p.add_argument("out_prefix")
    p.add_argument("--channel-ours", type=int, default=1)
    p.add_argument("--channel-ref", type=int, default=1)
    p.add_argument("--global-shift-zyx", type=float, nargs=3, default=[0, 0, 0])
    p.add_argument("--nz", type=int, default=5, help="z positions sampled")
    a = p.parse_args()

    meta = json.load(open(a.meta_json))
    vy, vx = float(meta["physical_size_y"]), float(meta["physical_size_x"])
    _, nz_t, ny_t, nx_t = meta["shape"]
    ox, oy = meta["lookup_tile_offset_x"], meta["lookup_tile_offset_y"]
    ch0 = meta["channels"][0]
    tiles = sorted({int(k.split("_")[0].split("-")[1]) for k in ox})
    tx = np.array([ox[f"tile-{t}_chan-{ch0}_z-0000"] for t in tiles])
    ty = -np.array([oy[f"tile-{t}_chan-{ch0}_z-0000"] for t in tiles])  # as in fusion
    x0s = np.round((tx - tx.min()) / vx).astype(int)
    y0s = np.round((ty - ty.min()) / vy).astype(int)
    cols, rows = np.unique(x0s), np.unique(y0s)
    print(
        f"{len(tiles)} tiles: {len(cols)} columns x {len(rows)} rows, tile {ny_t}x{nx_t} px"
    )

    do, so = open_level0(a.ours, a.channel_ours)
    dr, sr = open_level0(a.ref, a.channel_ref)
    gz, gy, gx = (int(round(v)) for v in a.global_shift_zyx)
    zs = [int(so[0] * f) for f in np.linspace(0.25, 0.75, a.nz)]
    print("ours", so, "ref", sr, "z samples", zs)

    def foreground_level(path, c):
        """Tissue/background threshold from a coarse level of the image."""
        fh = h5py.File(path, "r")
        lv = sorted(fh["DataSet"], key=lambda k: int(k.split()[-1]))[
            min(4, len(fh["DataSet"]) - 1)
        ]
        g = fh[f"DataSet/{lv}/TimePoint 0/Channel {c}"]
        sz = tuple(
            int(s(g.attrs[k])) for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX")
        )
        im = g["Data"][: sz[0], : sz[1], : sz[2]].astype(np.float32)
        bg, tissue = np.percentile(im[im > 0], [20, 70])
        return bg + 0.5 * (tissue - bg)

    fg_levels = {
        "ours": foreground_level(a.ours, a.channel_ours),
        "ref": foreground_level(a.ref, a.channel_ref),
    }
    fg_level = fg_levels["ours"]
    print("foreground levels", fg_levels)

    # 1. per-tile placement (ours -> ref)
    bz, by, bx = 64, 512, 256
    shifts = {}
    for t, x0, y0 in zip(tiles, x0s, y0s):
        res = []
        for z in zs:
            cy, cx = y0 + ny_t // 2, x0 + nx_t // 2
            box = (
                z - bz // 2,
                z + bz // 2,
                cy - by // 2,
                cy + by // 2,
                cx - bx // 2,
                cx + bx // 2,
            )
            A = read(do, so, *box)
            if (A > fg_level).mean() < 0.25:
                continue  # mostly background
            B = read(
                dr,
                sr,
                box[0] + gz,
                box[1] + gz,
                box[2] + gy,
                box[3] + gy,
                box[4] + gx,
                box[5] + gx,
            )
            d, peak = phase_shift(B, A)
            if peak > 0.002 and np.all(np.abs(d) < [16, 64, 64]):
                res.append(d + np.array([gz, gy, gx]))
        if res:
            shifts[t] = np.median(np.array(res), axis=0)
    print(f"tile placement measured for {len(shifts)}/{len(tiles)} tiles")
    with open(a.out_prefix + "_tile_shifts.csv", "w") as fp:
        fp.write("tile,y0,x0,dz,dy,dx\n")
        for t, v in shifts.items():
            fp.write(
                f"{t},{y0s[tiles.index(t)]},{x0s[tiles.index(t)]},{v[0]:.2f},{v[1]:.2f},{v[2]:.2f}\n"
            )
    allsh = np.array(list(shifts.values()))
    med = np.median(allsh, axis=0)
    rel = {
        t: (v - med) * np.array([float(meta["physical_size_z"]), vy, vx])
        for t, v in shifts.items()
    }

    # neighbour disagreement (um) across each seam
    pos = {t: (y0, x0) for t, x0, y0 in zip(tiles, x0s, y0s)}
    by_pos = {v: k for k, v in pos.items()}
    neigh = []
    for t, (y0, x0) in pos.items():
        for dyx, kind in (((0, None), "vertical"), ((None, 0), "horizontal")):
            if kind == "vertical":
                nxt = cols[cols > x0]
                key = (y0, nxt[0]) if len(nxt) else None
            else:
                nxt = rows[rows > y0]
                key = (nxt[0], x0) if len(nxt) else None
            u = by_pos.get(key) if key else None
            if u is not None and t in rel and u in rel:
                neigh.append((kind, t, u, float(np.linalg.norm(rel[t] - rel[u]))))

    # 2./3. seam sharpness and intensity step, per image (use measured global shift)
    gz, gy, gx = (int(round(v)) for v in med)
    flank = 80
    seam_rows = []
    for img_name, d, size, (oz, oy_, ox_) in (
        ("ours", do, so, (0, 0, 0)),
        ("ref", dr, sr, (gz, gy, gx)),
    ):
        for kind, starts, tile_len, other_len in (
            ("vertical", cols, nx_t, so[1]),
            ("horizontal", rows, ny_t, so[2]),
        ):
            for i in range(len(starts) - 1):
                bs, be = starts[i + 1], starts[i] + tile_len  # overlap band [bs, be)
                for z in zs:
                    zz = z + oz
                    if kind == "vertical":
                        sl = read(
                            d,
                            size,
                            zz,
                            zz + 1,
                            oy_,
                            oy_ + other_len,
                            bs - flank + ox_,
                            be + flank + ox_,
                        )[0]
                    else:
                        sl = read(
                            d,
                            size,
                            zz,
                            zz + 1,
                            bs - flank + oy_,
                            be + flank + oy_,
                            ox_,
                            ox_ + other_len,
                        )[0].T
                    # sl: (along-seam, across-seam) with band in the middle
                    fg_thr = fg_levels[img_name]
                    w = be - bs
                    parts = {
                        "left": sl[:, :flank],
                        "band": sl[:, flank : flank + w],
                        "right": sl[:, flank + w :],
                    }
                    seg = 512
                    for s0 in range(0, sl.shape[0] - seg + 1, seg):
                        fgfrac = min(
                            (v[s0 : s0 + seg] > fg_thr).mean() for v in parts.values()
                        )
                        if fgfrac < 0.6:
                            continue  # band or a flank is not (mostly) tissue
                        e = {
                            k: hf_energy(v[s0 : s0 + seg], v[s0 : s0 + seg] > 0)
                            for k, v in parts.items()
                        }
                        lm = np.log1p(parts["left"][s0 : s0 + seg]).mean()
                        rm = np.log1p(parts["right"][s0 : s0 + seg]).mean()
                        seam_rows.append(
                            {
                                "image": img_name,
                                "kind": kind,
                                "seam": i,
                                "z": z,
                                "seg": s0,
                                "sharpness_ratio": e["band"]
                                / np.mean([e["left"], e["right"]]),
                                "intensity_step": float(np.expm1(abs(rm - lm))),
                            }
                        )

    with open(a.out_prefix + "_seams.csv", "w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=list(seam_rows[0].keys()))
        w.writeheader()
        w.writerows(seam_rows)

    summary = {"tiles_measured": len(shifts), "global_shift_vox_zyx": med.tolist()}
    for kind in ("vertical", "horizontal"):
        nd = [v for k, _, _, v in neigh if k == kind]
        summary[f"placement_disagreement_um_{kind}"] = {
            "n": len(nd),
            "median": float(np.median(nd)) if nd else None,
            "p95": float(np.percentile(nd, 95)) if nd else None,
            "max": float(np.max(nd)) if nd else None,
        }
        for img in ("ours", "ref"):
            r = np.array(
                [
                    x["sharpness_ratio"]
                    for x in seam_rows
                    if x["image"] == img and x["kind"] == kind
                ]
            )
            st = np.array(
                [
                    x["intensity_step"]
                    for x in seam_rows
                    if x["image"] == img and x["kind"] == kind
                ]
            )
            summary[f"{img}_{kind}"] = {
                "n_segments": int(r.size),
                "sharpness_ratio_median": float(np.median(r)) if r.size else None,
                "sharpness_ratio_p05": float(np.percentile(r, 5)) if r.size else None,
                "frac_ratio_below_0.8": float((r < 0.8).mean()) if r.size else None,
                "intensity_step_median": float(np.median(st)) if st.size else None,
            }
    print(json.dumps(summary, indent=1))
    json.dump(summary, open(a.out_prefix + "_seams_summary.json", "w"), indent=1)

    # figures: tile displacement map and sharpness distributions
    fig, ax = plt.subplots(1, 3, figsize=(20, 7))
    grid = np.full((len(rows), len(cols), 3), np.nan)
    for t, v in rel.items():
        yi, xi = np.searchsorted(rows, pos[t][0]), np.searchsorted(cols, pos[t][1])
        grid[yi, xi] = v
    for k, (lab, comp) in enumerate([("dy (um)", 1), ("dx (um)", 2)]):
        lim = np.nanmax(np.abs(grid[..., 1:])) or 1
        im = ax[k].imshow(
            grid[..., comp], cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto"
        )
        ax[k].set_title(f"tile placement, ours vs reference (minus median): {lab}")
        ax[k].set_xlabel("tile column (x)")
        ax[k].set_ylabel("tile row (y)")
        fig.colorbar(im, ax=ax[k])
    data, labels = [], []
    for kind in ("vertical", "horizontal"):
        for img in ("ours", "ref"):
            data.append(
                [
                    x["sharpness_ratio"]
                    for x in seam_rows
                    if x["image"] == img and x["kind"] == kind
                ]
            )
            labels.append(f"{'ours' if img == 'ours' else 'reference'}\n{kind}")
    ax[2].boxplot(data, tick_labels=labels, showfliers=False)
    ax[2].axhline(1, color="k", lw=0.5)
    ax[2].set_title("seam sharpness: overlap band / single-tile flanks")
    fig.tight_layout()
    fig.savefig(a.out_prefix + "_seams.png", dpi=80)

    # example crops: the seam segments with the lowest sharpness ratio in ours
    worst = sorted(
        [x for x in seam_rows if x["image"] == "ours" and x["kind"] == "vertical"],
        key=lambda x: x["sharpness_ratio"],
    )[:3]
    if worst:
        fig, ax = plt.subplots(
            len(worst), 2, figsize=(10, 5 * len(worst)), squeeze=False
        )
        for r_, x in enumerate(worst):
            bs, be = cols[x["seam"] + 1], cols[x["seam"]] + nx_t
            y0, y1 = x["seg"], x["seg"] + 512
            for c_, (nm, d, size, (oz, oy_, ox_)) in enumerate(
                (("ours", do, so, (0, 0, 0)), ("reference", dr, sr, (gz, gy, gx)))
            ):
                sl = read(
                    d,
                    size,
                    x["z"] + oz,
                    x["z"] + oz + 1,
                    y0 + oy_,
                    y1 + oy_,
                    bs - 160 + ox_,
                    be + 160 + ox_,
                )[0]
                lo, hi = np.percentile(sl, [1, 99.5])
                ax[r_, c_].imshow(
                    np.clip((sl - lo) / (hi - lo + 1e-9), 0, 1), cmap="gray"
                )
                ax[r_, c_].axvline(160, color="y", lw=0.5)
                ax[r_, c_].axvline(160 + be - bs, color="y", lw=0.5)
                ax[r_, c_].set_title(
                    f"{nm}: vertical seam {x['seam']}, z {x['z']}, y {y0}, ratio(ours) {x['sharpness_ratio']:.2f}"
                )
                ax[r_, c_].axis("off")
        fig.tight_layout()
        fig.savefig(a.out_prefix + "_seam_crops.png", dpi=80)


if __name__ == "__main__":
    main()
