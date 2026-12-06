"""Compare two .ims files of the same image chunk by chunk (raw compressed bytes).

Usage: compare_ims_files.py a.ims b.ims [n_level0_samples]
Level 0: n random chunks per channel; levels >= 3: every chunk; prints the
fraction of identical chunks (and max abs difference of any differing chunks).
"""

import sys

import h5py
import numpy as np

a, b = h5py.File(sys.argv[1], "r"), h5py.File(sys.argv[2], "r")
n0 = int(sys.argv[3]) if len(sys.argv) > 3 else 500
rng = np.random.default_rng(0)
levels = sorted(a["DataSet"], key=lambda k: int(k.split()[-1]))
n_chan = len(a[f"DataSet/{levels[0]}/TimePoint 0"])
all_same = True
for li, lvl in enumerate(levels):
    if 0 < li < 3:
        continue
    for c in range(n_chan):
        da = a[f"DataSet/{lvl}/TimePoint 0/Channel {c}/Data"]
        db = b[f"DataSet/{lvl}/TimePoint 0/Channel {c}/Data"]
        assert da.shape == db.shape, (lvl, c, da.shape, db.shape)
        grid = [s // ch for s, ch in zip(da.shape, da.chunks)]
        if li == 0:
            idx = [tuple(int(rng.integers(0, g)) for g in grid) for _ in range(n0)]
        else:
            idx = list(np.ndindex(*grid))
        same, maxdiff = 0, 0
        for i in idx:
            off = tuple(k * ch for k, ch in zip(i, da.chunks))
            if da.id.read_direct_chunk(off)[1] == db.id.read_direct_chunk(off)[1]:
                same += 1
            else:
                sl = tuple(slice(o, o + ch) for o, ch in zip(off, da.chunks))
                maxdiff = max(
                    maxdiff, int(np.abs(da[sl].astype(int) - db[sl].astype(int)).max())
                )
        all_same &= same == len(idx)
        print(
            f"{lvl} ch{c}: {same}/{len(idx)} chunks identical, max abs diff {maxdiff}",
            flush=True,
        )
print("IDENTICAL" if all_same else "DIFFERENT")
