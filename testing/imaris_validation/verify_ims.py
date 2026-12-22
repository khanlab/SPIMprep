"""Check a full-size .ims written by spimprep_core (spimprep convert) against its source OME-Zarr.

- level 0: random chunks are bit-identical to the zarr (and padding is zero)
- level r>0: random blocks equal the 2x2x2 truncated mean of level r-1
- histograms sum to the number of (unpadded) voxels, attrs present
Usage: verify_ims.py in.ome.zarr out.ims [n_samples]
"""

import sys

import h5py
import numpy as np
import zarr

zpath, ims, n = sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 20
rng = np.random.default_rng(0)
z = zarr.open_group(zpath, mode="r")["0"]
f = h5py.File(ims, "r")
s = lambda v: b"".join(v).decode()
n_chan = z.shape[1]
levels = sorted(f["DataSet"], key=lambda k: int(k.split()[-1]))
ok = True


def size(g):
    return tuple(int(s(g.attrs[k])) for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX"))


for c in range(n_chan):
    g0 = f[f"DataSet/ResolutionLevel 0/TimePoint 0/Channel {c}"]
    d0 = g0["Data"]
    sz = size(g0)
    assert sz == z.shape[2:], (sz, z.shape)
    for _ in range(n):
        o = [
            int(rng.integers(0, d0.shape[i] // d0.chunks[i])) * d0.chunks[i]
            for i in range(3)
        ]
        sl = tuple(slice(o[i], o[i] + d0.chunks[i]) for i in range(3))
        a = d0[sl]
        src = z[
            (0, c)
            + tuple(slice(o[i], min(o[i] + d0.chunks[i], sz[i])) for i in range(3))
        ]
        b = np.zeros_like(a)
        b[tuple(slice(0, n) for n in src.shape)] = src
        if not np.array_equal(a, b):
            ok = False
            print("level0 mismatch", c, o)
    for r in range(1, len(levels)):
        gp = f[f"DataSet/ResolutionLevel {r-1}/TimePoint 0/Channel {c}"]
        g = f[f"DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}"]
        szp, szr = size(gp), size(g)
        fac = [2 if szr[i] < szp[i] else 1 for i in range(3)]
        for _ in range(max(2, n // 4)):
            o = [int(rng.integers(0, max(1, szr[i] - 16))) for i in range(3)]
            e = [min(o[i] + 16, szr[i]) for i in range(3)]
            a = g["Data"][tuple(slice(o[i], e[i]) for i in range(3))]
            p = gp["Data"][
                tuple(slice(o[i] * fac[i], e[i] * fac[i]) for i in range(3))
            ].astype(np.uint32)
            p = p.reshape(
                e[0] - o[0], fac[0], e[1] - o[1], fac[1], e[2] - o[2], fac[2]
            ).sum((1, 3, 5))
            if not np.array_equal(a, (p // int(np.prod(fac))).astype(a.dtype)):
                ok = False
                print("pyramid mismatch", c, r, o)
        h = g["Histogram"][:]
        if int(h.sum()) != int(np.prod(szr)):
            ok = False
            print("histogram sum", c, r, h.sum(), np.prod(szr))
    print(f"channel {c}: checked {n} level-0 chunks and {len(levels)-1} pyramid levels")
print(
    "levels:", [(l, f[f"DataSet/{l}/TimePoint 0/Channel 0/Data"].shape) for l in levels]
)
print(
    "channels:", [s(f[f"DataSetInfo/Channel {c}"].attrs["Name"]) for c in range(n_chan)]
)
print("ALL OK" if ok else "MISMATCH")
