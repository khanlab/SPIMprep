# replicate original tif_to_zarr.py (zstack path) for ONE tile: tifffile.imread(C00, aszarr=True) -> multi-file CZYX series
import tifffile, dask.array as da, time, sys, zarr

f = sys.argv[1]
t = time.time()
store = tifffile.imread(f, aszarr=True)
arr = da.from_zarr(store)
t_open = time.time() - t
print(
    "old: open/graph build for 1 tile (3 channel files):",
    round(t_open, 1),
    "s",
    arr.shape,
    arr.chunksize,
    flush=True,
)
t = time.time()
x = arr[:, 500:532].compute(scheduler="threads", num_workers=32)
dt = time.time() - t
print(
    "old: read 32 planes x 3 ch:",
    round(dt, 1),
    "s",
    round(x.nbytes / dt / 1e6),
    "MB/s",
    flush=True,
)
sys.path.insert(0, "/tmp/SPIMprep/workflow")
from lib.blaze_tif import BlazeTiff
from concurrent.futures import ThreadPoolExecutor

fs = [f.replace("_C00.", "_C0%d." % c) for c in range(3)]
t = time.time()
rs = [BlazeTiff(p) for p in fs]
print("new: open 3 files", round(time.time() - t, 2), "s", flush=True)
t = time.time()
with ThreadPoolExecutor(3) as ex:
    y = list(ex.map(lambda r: r.read(1500, 1532), rs))
dt = time.time() - t
print(
    "new: read 32 planes x 3 ch:",
    round(dt, 2),
    "s",
    round(sum(a.nbytes for a in y) / dt / 1e6),
    "MB/s",
)
