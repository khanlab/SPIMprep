# import N tiles x 3 channels, z-range, with threads or processes (fast reader in both)
import sys, time, os, numpy as np, zarr, multiprocessing as mp
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor

sys.path.insert(0, "/tmp/SPIMprep/workflow")
from lib.blaze_tif import BlazeTiff

D = "/nfs/trident3/lightsheet/prado/mouse_app_lecanemab_batch4/raw/tiff_4x/261111_15-33-11_Batch/261111_a_as316f1 vehicle 12m e3_abeta 647_cd31 RedX iba1 488- 4x1_15-33-22"
P = (
    D
    + "/15-33-22_a_as316f1 vehicle 12m e3_abeta 647_cd31 RedX iba1 488- 4x1_Blaze[{r:02d} x {c:02d}]_C{ch:02d}.ome.tif"
)
mode, cols, nz, nw = (
    sys.argv[1],
    [int(x) for x in sys.argv[2].split(",")],
    int(sys.argv[3]),
    int(sys.argv[4]),
)
tiles = [(r, c) for r in range(4) for c in cols]
readers = {
    (i, ch): BlazeTiff(P.format(r=r, c=c, ch=ch))
    for i, (r, c) in enumerate(tiles)
    for ch in range(3)
}
out_path = f"/tmp/work/bench/import_{mode}.zarr"
zarr.create_array(
    store=out_path,
    shape=(len(tiles), 3, nz, 2560, 434),
    chunks=(1, 1, 1, 2560, 434),
    dtype="uint16",
    compressors=zarr.codecs.BloscCodec(
        cname="lz4", clevel=5, shuffle=zarr.codecs.BloscShuffle.bitshuffle
    ),
    overwrite=True,
)
_o = None


def work(t, ch, z0):
    global _o
    if _o is None:
        _o = zarr.open_array(out_path, mode="r+")
    d = readers[(t, ch)].read(z0, z0 + 32)
    _o[t, ch, z0 : z0 + 32] = (d * np.float32(0.5)).astype("uint16")
    return d.nbytes


tasks = [
    (t, ch, z0) for z0 in range(0, nz, 32) for t in range(len(tiles)) for ch in range(3)
]
t0 = time.time()
ex = (
    ThreadPoolExecutor(nw)
    if mode == "threads"
    else ProcessPoolExecutor(nw, mp_context=mp.get_context("fork"))
)
with ex:
    tot = sum(f.result() for f in [ex.submit(work, *t) for t in tasks])
dt = time.time() - t0
print(
    f"RESULT import {mode} {nw} workers: {tot/1e9:.1f} GB in {dt:.1f}s = {tot/1e9/dt:.2f} GB/s"
)
