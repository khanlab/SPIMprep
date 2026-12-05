"""Write reference .ims level 3 (all channels) to an OME-Zarr (v2, NGFF 0.4, 256^3 chunks)."""

import sys, h5py, numpy as np, zarr, json

ims, out = sys.argv[1], sys.argv[2]
f = h5py.File(ims, "r")
s = lambda v: b"".join(v).decode()
r = 3
chans = []
for c in range(3):
    g = f[f"DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}"]
    sz = tuple(int(s(g.attrs[k])) for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX"))
    chans.append(g["Data"][: sz[0], : sz[1], : sz[2]])
a = np.stack(chans)[None]
g = zarr.open_group(out, mode="w", zarr_format=2)
d = g.create_array(
    "0", shape=a.shape, chunks=(1, 1, 256, 256, 256), dtype="u2", fill_value=0
)
d[:] = a
vs = [2.75 * 8, 1.625 * 8, 1.625 * 8]
g.attrs["multiscales"] = [
    {
        "version": "0.4",
        "axes": [{"name": "t", "type": "time"}, {"name": "c", "type": "channel"}]
        + [{"name": n, "type": "space", "unit": "micrometer"} for n in "zyx"],
        "datasets": [
            {
                "path": "0",
                "coordinateTransformations": [{"type": "scale", "scale": [1, 1] + vs}],
            }
        ],
    }
]
print(a.shape)
