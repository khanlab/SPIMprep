"""Compare two fused OME-Zarrs (e.g. standalone vs the Snakemake pipeline).

    python -m spimprep_core.compare A.ome.zarr B.ome.zarr [--level 0]
        [--affines A.npz B.npz]

Reports per channel: shapes, physical origin/spacing, normalised cross
correlation, and absolute differences (relative to the intensity range).

Memory-safe: the common box is streamed one channel and one z-slab at a time
and y-band if a plane is too large (float32 blocks of about --slab-mb; sums and
products accumulated in float64 in small pieces), so peak memory is a few
blocks, not the volume. Percentiles come from
histograms: exact for integer data, binned (65536 bins over the observed
range) for float data.
"""

from __future__ import annotations

import argparse
import json

import numpy as np
import zarr

_NBINS_FLOAT = 1 << 16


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


def _n_channels(arr):
    return arr.shape[-4] if arr.ndim >= 4 else 1


def _read(arr, c, zs, ys, xs):
    """arr[..., c, zs, ys, xs] (leading axes at 0) as float32 zyx."""
    lead = (0,) * (arr.ndim - 4) + ((c,) if arr.ndim >= 4 else ())
    return np.asarray(arr[lead + (zs, ys, xs)], dtype=np.float32)


def _block_shape(arr, nz, ny, nx, z_step, target_bytes):
    """(z planes, y rows) per block: about target_bytes as float32 per image.

    Whole chunks where they fit (z, then y); otherwise partial chunks.
    """
    zc, yc = arr.chunks[-3], arr.chunks[-2]
    plane = 4 * ny * nx
    planes = max(1, target_bytes // plane) * z_step
    if planes >= zc:
        planes = (planes // zc) * zc
    planes = max(z_step, min(planes - planes % z_step, nz))
    if planes > z_step or plane <= target_bytes:
        return planes, ny
    rows = max(1, target_bytes // (4 * nx))
    if rows >= yc:
        rows = (rows // yc) * yc
    return z_step, min(rows, ny)


_PIECE = 1 << 22  # elements per float64 piece for products


class _Hist:
    """Streaming histogram for percentiles; exact for integer values."""

    def __init__(self, lo, hi, integer):
        self.lo = lo
        self.integer = integer and (hi - lo) < (1 << 26)
        if self.integer:
            self.width = 1.0
            n = int(hi - lo) + 1
        else:
            n = _NBINS_FLOAT
            self.width = (hi - lo) / n or 1.0
        self.counts = np.zeros(n, np.int64)

    def add(self, v):
        idx = ((v.ravel() - self.lo) / self.width).astype(np.int64)
        np.clip(idx, 0, len(self.counts) - 1, out=idx)
        self.counts += np.bincount(idx, minlength=len(self.counts))

    def percentile(self, q):
        """Like np.percentile(method='lower') for integer data."""
        cum = np.cumsum(self.counts)
        k = int(np.floor(q / 100.0 * (cum[-1] - 1)))
        i = int(np.searchsorted(cum, k, side="right"))
        return self.lo + i * self.width


def _compare_channel(a, b, c, box_a, box_b, z_step, block):
    (za, ya, xa), (zb, yb, xb) = box_a, box_b
    nz, ny = za.stop - za.start, ya.stop - ya.start
    bz, by = block
    integer = np.issubdtype(a.dtype, np.integer) and np.issubdtype(
        b.dtype, np.integer
    )

    def slabs():
        for z0 in range(0, nz, bz):
            z1 = min(z0 + bz, nz)
            for y0 in range(0, ny, by):
                y1 = min(y0 + by, ny)
                x = _read(
                    a,
                    c,
                    slice(za.start + z0, za.start + z1, z_step),
                    slice(ya.start + y0, ya.start + y1),
                    xa,
                )
                y = _read(
                    b,
                    c,
                    slice(zb.start + z0, zb.start + z1, z_step),
                    slice(yb.start + y0, yb.start + y1),
                    xb,
                )
                yield x, y

    # pass 1: counts, sums, extremes
    n = n_ident = 0
    sx = sy = 0.0
    lo, hi, dmax = np.inf, -np.inf, 0.0
    for x, y in slabs():
        n += x.size
        sx += float(x.sum(dtype=np.float64))
        sy += float(y.sum(dtype=np.float64))
        lo = min(lo, float(x.min()), float(y.min()))
        hi = max(hi, float(x.max()), float(y.max()))
        d = np.abs(x - y)
        dmax = max(dmax, float(d.max()))
        n_ident += int(np.count_nonzero(d == 0))
    mx, my = sx / n, sy / n

    # pass 2: centred products (float64 per plane), histograms
    sxx = syy = sxy = sad = 0.0
    hv = _Hist(lo, hi, integer)
    hd = _Hist(0.0, dmax, integer)
    for x, y in slabs():
        hv.add(x)
        hv.add(y)
        d = np.abs(x - y)
        hd.add(d)
        sad += float(d.sum(dtype=np.float64))
        del d
        x, y = x.ravel(), y.ravel()
        for i in range(0, x.size, _PIECE):
            xp = x[i : i + _PIECE].astype(np.float64) - mx
            yp = y[i : i + _PIECE].astype(np.float64) - my
            sxx += float(xp @ xp)
            syy += float(yp @ yp)
            sxy += float(xp @ yp)
    rng = (hv.percentile(99.9) - lo) or 1.0
    return {
        "ncc": float(sxy / np.sqrt(sxx * syy + 1e-12)),
        "mean_a": mx,
        "mean_b": my,
        "mean_abs_diff_rel": float(sad / n / rng),
        "p99_abs_diff_rel": float(hd.percentile(99) / rng),
        "max_abs_diff_rel": float(dmax / rng),
        "frac_identical": n_ident / n,
    }


def compare_ome_zarr(
    a_path, b_path, level: int = 0, z_step: int = 1, slab_mb: int = 512
) -> dict:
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
    if _n_channels(a) != _n_channels(b):
        out["error"] = "channel counts differ"
        return out
    off = np.round((ob - oa) / sa).astype(int)  # b origin in a voxels
    lo_a = np.maximum(0, off)
    lo_b = np.maximum(0, -off)
    n = np.minimum(np.array(a.shape[-3:]) - lo_a, np.array(b.shape[-3:]) - lo_b)
    if (n <= 0).any():
        out["error"] = "no overlap"
        return out
    box_a = tuple(slice(int(l), int(l + k)) for l, k in zip(lo_a, n))
    box_b = tuple(slice(int(l), int(l + k)) for l, k in zip(lo_b, n))
    out["voxel_offset_b_in_a"] = off.tolist()
    out["common_shape"] = [_n_channels(a), len(range(0, int(n[0]), z_step))] + [
        int(k) for k in n[1:]
    ]
    block = _block_shape(a, int(n[0]), int(n[1]), int(n[2]), z_step, slab_mb << 20)
    for c in range(_n_channels(a)):
        out["channels"].append(
            _compare_channel(a, b, c, box_a, box_b, z_step, block)
        )
    return out


def compare_affines(a_path, b_path) -> dict:
    """Max |difference| per key of two affines npz files."""
    a, b = np.load(a_path), np.load(b_path)
    out = {
        "keys_a_only": sorted(set(a.files) - set(b.files)),
        "keys_b_only": sorted(set(b.files) - set(a.files)),
        "max_abs_diff": {},
    }
    for k in sorted(set(a.files) & set(b.files)):
        out["max_abs_diff"][k] = float(np.abs(a[k] - b[k]).max())
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m spimprep_core.compare")
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--level", type=int, default=0)
    ap.add_argument("--z-step", type=int, default=1)
    ap.add_argument(
        "--slab-mb",
        type=int,
        default=512,
        help="approximate float32 size of one block per image (default 512)",
    )
    ap.add_argument(
        "--affines",
        nargs=2,
        metavar=("A_NPZ", "B_NPZ"),
        help="also compare two registration affines files",
    )
    args = ap.parse_args(argv)
    res = compare_ome_zarr(args.a, args.b, args.level, args.z_step, args.slab_mb)
    if args.affines:
        res["affines"] = compare_affines(*args.affines)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
