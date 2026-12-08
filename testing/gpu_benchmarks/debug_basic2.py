import zarr, numpy as np, time, warnings, multiprocessing as mp

warnings.filterwarnings("ignore")
from concurrent.futures import ProcessPoolExecutor
from basicpy import BaSiC
from skimage.measure import block_reduce

P = "/tmp/work/run/work/sub-as316f1/micr/sub-as316f1_sample-brain_acq-blaze4x_desc-raw_SPIM.zarr"


def load(tz):
    t, z = tz
    return block_reduce(
        zarr.open_array(P, mode="r")[t, 1, z].astype(np.float32), (4, 4), np.mean
    )


rng = np.random.default_rng(0)
all_idx = [(t, z) for t in range(24) for z in range(2587)]
sel = rng.choice(len(all_idx), size=5000, replace=False)
idx = [all_idx[i] for i in sorted(sel)]
t = time.time()
with ProcessPoolExecutor(16, mp_context=mp.get_context("fork")) as ex:
    ims = np.stack(list(ex.map(load, idx, chunksize=16)))
print("load", time.time() - t, ims.shape, np.isnan(ims).sum(), ims.min(), ims.max())
np.save("/tmp/work/bench/basic_sample5000_ch1.npy", ims)
opts = dict(
    get_darkfield=True,
    smoothness_flatfield=1.0,
    smoothness_darkfield=1.0,
    sparse_cost_darkfield=0.01,
)
for n in [1000, 2000, 5000]:
    for dev in ["cuda"]:
        b = BaSiC(device=dev, **opts)
        t = time.time()
        b.fit(ims[:n])
        print(
            n,
            dev,
            round(time.time() - t, 1),
            "nan",
            np.isnan(b.flatfield).sum(),
            np.nanmin(b.flatfield),
            np.nanmax(b.flatfield),
        )
