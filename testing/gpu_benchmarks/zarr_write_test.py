import zarr, time, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor

p = "/tmp/work/bench/wtest.zarr"


def mk():
    return zarr.create_array(
        store=p,
        shape=(32, 256, 2560, 434),
        chunks=(1, 256, 256, 256),
        dtype="uint16",
        compressors=zarr.codecs.BloscCodec(
            cname="lz4", clevel=5, shuffle=zarr.codecs.BloscShuffle.bitshuffle
        ),
        overwrite=True,
    )


data = (np.random.default_rng(0).normal(1000, 100, (256, 2560, 434))).astype("uint16")


def wr(i):
    a = zarr.open_array(p, mode="r+")
    a[i] = data
    return data.nbytes


mode, n = sys.argv[1], int(sys.argv[2])
if __name__ == "__main__":
    mk()
    t = time.time()
    Pool = ThreadPoolExecutor if mode == "threads" else ProcessPoolExecutor
    with Pool(n) as ex:
        tot = sum(ex.map(wr, range(32)))
    dt = time.time() - t
    print(mode, n, round(tot / dt / 1e9, 2), "GB/s")
