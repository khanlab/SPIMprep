"""Compare our .ims levels [0..] with reference .ims levels [off..]."""

import sys, h5py, numpy as np

ours, ref, off = sys.argv[1], sys.argv[2], int(sys.argv[3])
a, b = h5py.File(ours, "r"), h5py.File(ref, "r")
s = lambda v: (
    b"".join(v).decode()
    if getattr(v, "dtype", None) is not None and v.dtype.kind == "S"
    else v
)
nl = len(a["DataSet"])
print("levels ours", nl, "ref", len(b["DataSet"]) - off)
ok = True
for r in range(nl):
    for c in range(3):
        ga = a[f"DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}"]
        gb = b[f"DataSet/ResolutionLevel {r+off}/TimePoint 0/Channel {c}"]
        da, db = ga["Data"], gb["Data"]
        same_layout = (
            da.shape,
            da.chunks,
            da.compression,
            da.compression_opts,
            da.shuffle,
        ) == (db.shape, db.chunks, db.compression, db.compression_opts, db.shuffle)
        eq = np.array_equal(da[:], db[:])
        attrs = {k: (s(ga.attrs[k]), s(gb.attrs[k])) for k in gb.attrs}
        attr_ok = all(x == y for x, y in attrs.values())
        h_ok = all(
            np.array_equal(ga[k][:], gb[k][:]) for k in ("Histogram", "Histogram1024")
        )
        ok &= same_layout and eq and attr_ok and h_ok
        print(
            r,
            c,
            "layout",
            same_layout,
            "data",
            eq,
            "hist",
            h_ok,
            "attrs",
            attr_ok,
            "" if attr_ok else {k: v for k, v in attrs.items() if v[0] != v[1]},
        )
print("thumb", a["Thumbnail/Data"].shape, "ref", b["Thumbnail/Data"].shape)
for c in range(3):
    print(
        "chan",
        c,
        {
            k: s(v)
            for k, v in a[f"DataSetInfo/Channel {c}"].attrs.items()
            if k in ("Name", "Color", "ColorRange")
        },
    )
print("ALL OK" if ok else "MISMATCH")
