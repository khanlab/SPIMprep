import zarr, time, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor

print(
    zarr.__version__,
    dict(zarr.config.get("async")),
    zarr.config.get("threading"),
    zarr.config.get("codec_pipeline"),
)
p = "/tmp/work/run/work/sub-as316f1/micr/sub-as316f1_sample-brain_acq-blaze4x_desc-raw_SPIM.zarr"
mode = sys.argv[1]
if mode == "cfg":
    zarr.config.set({"threading.max_workers": 64, "async.concurrency": 256})
a = zarr.open_array(p, mode="r")


def rd(i):
    return a[i % 24, 2, 2000 + (i // 24) * 32 : 2000 + (i // 24) * 32 + 32].nbytes


n = int(sys.argv[2])
t = time.time()
with ThreadPoolExecutor(n) as ex:
    tot = sum(ex.map(rd, range(48)))
dt = time.time() - t
print(mode, n, "threads", round(tot / dt / 1e9, 2), "GB/s")
