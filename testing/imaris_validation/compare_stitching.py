"""Compare our stitched .ims with a reference stitched .ims of the same sample.

Both files are read at a coarse pyramid level. The script
1. reports sizes and physical extents,
2. finds the axis flips + translation that best align ours to the reference
   (3D phase correlation at a coarse level, refined by NCC one level finer),
3. reports NCC in the overlap (global and per block), the linear intensity
   relation, and the fraction of low-NCC blocks (local misalignment / seams),
4. writes aligned orthogonal slices (ours / reference / checkerboard) and the
   block-NCC map as PNGs, and a JSON summary.

Usage: compare_stitching.py ours.ims ref.ims out_prefix [--channel-ours 1 --channel-ref 1
       --level 3 --block 32]
"""

import argparse
import itertools
import json

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

s = lambda v: b"".join(v).decode()


def load(path, level, c):
    f = h5py.File(path, "r")
    g = f[f"DataSet/ResolutionLevel {level}/TimePoint 0/Channel {c}"]
    sz = tuple(int(s(g.attrs[k])) for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX"))
    img = f["DataSetInfo/Image"].attrs
    full = tuple(int(s(img[k])) for k in ("Z", "Y", "X"))
    ext = [float(s(img[f"ExtMax{i}"])) - float(s(img[f"ExtMin{i}"])) for i in (2, 1, 0)]
    vox = tuple(e / n for e, n in zip(ext, sz))
    name = s(f[f"DataSetInfo/Channel {c}"].attrs["Name"])
    return g["Data"][: sz[0], : sz[1], : sz[2]].astype(np.float32), vox, full, ext, name


def norm(a):
    a = np.log1p(a)
    m = a > np.percentile(a, 50)  # foreground-ish
    a = (a - a[m].mean()) / (a[m].std() + 1e-6)
    return a


def phase_corr(a, b):
    shape = [x + y for x, y in zip(a.shape, b.shape)]
    A = np.fft.rfftn(a, shape)
    B = np.fft.rfftn(b, shape)
    R = A * np.conj(B)
    R /= np.abs(R) + 1e-9
    r = np.fft.irfftn(R, shape)
    i = np.unravel_index(np.argmax(r), r.shape)
    shift = [ii if ii < n // 2 else ii - n for ii, n in zip(i, shape)]
    return float(r[i]), shift  # a[x] ~ b[x - shift]


def overlap(a, b, shift):
    """Crops of a and b that overlap when b is shifted by shift."""
    sa, sb = [], []
    for n_a, n_b, d in zip(a.shape, b.shape, shift):
        lo, hi = max(0, d), min(n_a, n_b + d)
        sa.append(slice(lo, hi))
        sb.append(slice(lo - d, hi - d))
    return a[tuple(sa)], b[tuple(sb)]


def ncc(x, y):
    x = x - x.mean()
    y = y - y.mean()
    return float((x * y).sum() / (np.sqrt((x * x).sum() * (y * y).sum()) + 1e-9))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("ours")
    p.add_argument("ref")
    p.add_argument("out_prefix")
    p.add_argument("--channel-ours", type=int, default=1)
    p.add_argument("--channel-ref", type=int, default=1)
    p.add_argument(
        "--level", type=int, default=3, help="level for NCC (coarse search at level+1)"
    )
    p.add_argument("--block", type=int, default=32)
    a = p.parse_args()

    L = a.level
    o4, vo4, fo, eo, no = load(a.ours, L + 1, a.channel_ours)
    r4, vr4, fr, er, nr = load(a.ref, L + 1, a.channel_ref)
    summary = {
        "ours": {"file": a.ours, "channel": no, "size_zyx": fo, "extent_um_zyx": eo},
        "ref": {"file": a.ref, "channel": nr, "size_zyx": fr, "extent_um_zyx": er},
        "voxel_um_level": {"ours": vo4, "ref": vr4, "level": L + 1},
    }
    print(json.dumps(summary, indent=1))

    # 1. flips + translation at the coarse level
    rn = norm(r4)
    best = None
    for flips in itertools.product([False, True], repeat=3):
        on = norm(
            o4[tuple(slice(None, None, -1) if fl else slice(None) for fl in flips)]
        )
        peak, shift = phase_corr(rn, on)
        rc, oc = overlap(rn, on, shift)
        score = ncc(rc, oc) if min(rc.shape) > 4 else -1
        print(
            "flips zyx",
            flips,
            "peak",
            round(peak, 4),
            "shift",
            shift,
            "ncc",
            round(score, 3),
        )
        if best is None or score > best[0]:
            best = (score, flips, shift)
    _, flips, shift4 = best
    summary["flips_zyx"] = flips

    # 2. refine at level L
    o, vo, *_ = load(a.ours, L, a.channel_ours)
    r, vr, *_ = load(a.ref, L, a.channel_ref)
    o = o[tuple(slice(None, None, -1) if fl else slice(None) for fl in flips)]
    on, rn = norm(o), norm(r)
    base = [2 * d for d in shift4]
    cands = []
    for dz, dy, dx in itertools.product(range(-2, 3), repeat=3):
        sh = [base[0] + dz, base[1] + dy, base[2] + dx]
        rc, oc = overlap(rn, on, sh)
        cands.append((ncc(rc[::2, ::2, ::2], oc[::2, ::2, ::2]), sh))
    score, shift = max(cands)
    rc, oc = overlap(r, o, shift)
    rcn, ocn = overlap(rn, on, shift)
    g_ncc = ncc(rcn, ocn)
    fg = rc > np.percentile(rc, 60)
    slope, icpt = np.polyfit(oc[fg][::97], rc[fg][::97], 1)
    shift_um = [d * v for d, v in zip(shift, vr)]
    print(
        f"level {L}: shift (vox) {shift} = {np.round(shift_um, 1)} um, NCC {g_ncc:.4f}"
    )
    print(f"intensity: ref ~ {slope:.3f} * ours + {icpt:.1f}")

    # 3. block NCC
    B = a.block
    nb = [n // B for n in rcn.shape]
    bmap = np.full(nb, np.nan, dtype=np.float32)
    for i, j, k in itertools.product(*map(range, nb)):
        sl = (
            slice(i * B, (i + 1) * B),
            slice(j * B, (j + 1) * B),
            slice(k * B, (k + 1) * B),
        )
        if fg[sl].mean() > 0.25:
            bmap[i, j, k] = ncc(rcn[sl], ocn[sl])
    valid = bmap[np.isfinite(bmap)]
    summary.update(
        {
            "level": L,
            "voxel_um_ref": vr,
            "shift_vox": shift,
            "shift_um": shift_um,
            "overlap_shape": rc.shape,
            "ncc_global": g_ncc,
            "intensity_fit_ref_vs_ours": [float(slope), float(icpt)],
            "block_ncc": {
                "block": B,
                "n": int(valid.size),
                "median": float(np.median(valid)) if valid.size else None,
                "p05": float(np.percentile(valid, 5)) if valid.size else None,
                "frac_below_0.5": float((valid < 0.5).mean()) if valid.size else None,
            },
        }
    )
    print(json.dumps(summary["block_ncc"]))

    # 4. figures
    def disp(x):
        lo, hi = np.percentile(x, [1, 99.7])
        return np.clip((x - lo) / (hi - lo + 1e-9), 0, 1)

    mids = [n // 2 for n in rc.shape]
    views = [
        ("axial (z)", lambda v: v[mids[0]]),
        ("coronal (y)", lambda v: v[:, mids[1]]),
        ("sagittal (x)", lambda v: v[:, :, mids[2]]),
    ]
    fig, ax = plt.subplots(3, 4, figsize=(20, 14))
    for row, (title, fn) in enumerate(views):
        A, Bv = disp(fn(oc)), disp(fn(rc))
        yy, xx = np.indices(A.shape)
        cb = np.where(((yy // 32) + (xx // 32)) % 2 == 0, A, Bv)
        ax[row, 0].imshow(A, cmap="gray")
        ax[row, 0].set_title(f"ours {title}")
        ax[row, 1].imshow(Bv, cmap="gray")
        ax[row, 1].set_title(f"reference {title}")
        ax[row, 2].imshow(np.dstack([A, Bv, A]))
        ax[row, 2].set_title("overlay (ours magenta, reference green)")
        ax[row, 3].imshow(cb, cmap="gray")
        ax[row, 3].set_title("checkerboard")
        for c in range(4):
            ax[row, c].axis("off")
    fig.suptitle(f"{no} vs {nr}, level {L}, NCC {g_ncc:.3f}")
    fig.tight_layout()
    fig.savefig(a.out_prefix + "_slices.png", dpi=80)

    fig, ax = plt.subplots(1, 3, figsize=(18, 6))
    for i, (t, m) in enumerate(
        [
            ("min over z", np.nanmin(bmap, 0)),
            ("min over y", np.nanmin(bmap, 1)),
            ("min over x", np.nanmin(bmap, 2)),
        ]
    ):
        im = ax[i].imshow(m, vmin=0, vmax=1, cmap="viridis")
        ax[i].set_title(f"block NCC ({B}^3 at level {L}), {t}")
    fig.colorbar(im, ax=ax)
    fig.savefig(a.out_prefix + "_blockncc.png", dpi=80)

    with open(a.out_prefix + "_summary.json", "w") as fp:
        json.dump(
            summary,
            fp,
            indent=1,
            default=lambda x: list(x) if isinstance(x, tuple) else str(x),
        )


if __name__ == "__main__":
    main()
