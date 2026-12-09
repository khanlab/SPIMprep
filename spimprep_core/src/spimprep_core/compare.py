"""Compare two fused OME-Zarrs (e.g. standalone vs the Snakemake pipeline).

    python -m spimprep_core.compare A.ome.zarr B.ome.zarr [--level 0]

Reports per channel: shapes, physical origin/spacing, normalised cross
correlation, and absolute differences (relative to the intensity range).
"""

from __future__ import annotations

import argparse
import json

import numpy as np
import zarr


def _level(path, level):
    g = zarr.open_group(str(path), mode="r")
    ms = (
        g.attrs["multiscales"][0]
        if "multiscales" in g.attrs
        else g.attrs["ome"]["multiscales"][0]
    )
    ds = ms["datasets"][level]
    tr = {t["type"]: t for t in ds["coordinateTransformations"]}
    scale = np.array(tr["scale"]["scale"][-3:], float)
    origin = np.array(
        tr.get("translation", {"translation": [0, 0, 0]})["translation"][-3:], float
    )
    arr = g[ds["path"]]
    return arr, scale, origin


def _as_czyx(a):
    a = np.asarray(a)
    while a.ndim > 4:
        a = a[0]
    return a


def compare_ome_zarr(a_path, b_path, level: int = 0, z_step: int = 1) -> dict:
    a, sa, oa = _level(a_path, level)
    b, sb, ob = _level(b_path, level)
    out = {
        "shape_a": list(a.shape),
        "shape_b": list(b.shape),
        "spacing_a": sa.tolist(),
        "spacing_b": sb.tolist(),
        "origin_a": oa.tolist(),
        "origin_b": ob.tolist(),
        "channels": [],
    }
    # common world box, in voxels of a (spacings must match)
    if not np.allclose(sa, sb):
        out["error"] = "spacings differ"
        return out
    A = _as_czyx(a[...])[:, ::z_step]
    B = _as_czyx(b[...])[:, ::z_step]
    off = np.round((ob - oa) / sa).astype(int)  # b origin in a voxels
    lo_a = np.maximum(0, off)
    lo_b = np.maximum(0, -off)
    n = np.minimum(np.array(A.shape[1:]) - lo_a, np.array(B.shape[1:]) - lo_b)
    n[0] = min(A.shape[1] - lo_a[0] // z_step, B.shape[1] - lo_b[0] // z_step)
    sl_a = (slice(None),) + tuple(slice(l, l + k) for l, k in zip(lo_a, n))
    sl_b = (slice(None),) + tuple(slice(l, l + k) for l, k in zip(lo_b, n))
    A, B = A[sl_a].astype(np.float64), B[sl_b].astype(np.float64)
    out["voxel_offset_b_in_a"] = off.tolist()
    out["common_shape"] = list(A.shape)
    for c in range(A.shape[0]):
        x, y = A[c].ravel(), B[c].ravel()
        xm, ym = x - x.mean(), y - y.mean()
        ncc = float(
            (xm * ym).sum() / np.sqrt((xm * xm).sum() * (ym * ym).sum() + 1e-12)
        )
        d = np.abs(x - y)
        rng = (
            float(np.percentile(np.concatenate([x, y]), 99.9) - min(x.min(), y.min()))
            or 1.0
        )
        out["channels"].append(
            {
                "ncc": ncc,
                "mean_a": float(x.mean()),
                "mean_b": float(y.mean()),
                "mean_abs_diff_rel": float(d.mean() / rng),
                "p99_abs_diff_rel": float(np.percentile(d, 99) / rng),
                "frac_identical": float((d == 0).mean()),
            }
        )
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m spimprep_core.compare")
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--level", type=int, default=0)
    ap.add_argument("--z-step", type=int, default=1)
    args = ap.parse_args(argv)
    print(
        json.dumps(compare_ome_zarr(args.a, args.b, args.level, args.z_step), indent=1)
    )


if __name__ == "__main__":
    main()
