import sys, time, numpy as np, tifffile

sys.path.insert(0, "/tmp/SPIMprep/workflow")
from lib.blaze_tif import BlazeTiff

f = sys.argv[1]
t = time.time()
b = BlazeTiff(f)
print("open+validate", round(time.time() - t, 3), "s fast=", b.fast, b.shape, b.stride)
t = time.time()
a = b.read(1000, 1064)
dt = time.time() - t
print("slab 64 planes", round(dt, 2), "s", round(a.nbytes / dt / 1e6), "MB/s")
with tifffile.TiffFile(f, _multifile=False) as tf:
    for z in [0, 1, 1000, 1063, b.nz - 1]:
        ref = tf.pages[z].asarray() if z < 5 else None
    # random pages via direct IFD access is slow; just compare a few via pages index (walks chain)
    t = time.time()
    for z in [0, 1, 1000, 1063, b.nz - 1]:
        ref = tf.pages[z].asarray()
        mine = b[z]
        assert np.array_equal(ref, mine), z
    print(
        "equal to tifffile on pages 0,1,1000,1063,last; tifffile walk took",
        round(time.time() - t, 1),
        "s",
    )
