"""Blaze OME-TIFF z-stacks -> flatfield-corrected zarr, in a single pass.

Replaces blaze_tif_to_zarr + fit_basic_flatfield_corr + apply_basic_flatfield_corr,
without ever writing the raw zarr. The raw TIFFs are usually on network storage,
and reading them is by far the slowest part, so everything else is arranged to
keep the network reads going:

1. sample planes are read from the TIFFs and block-averaged, for all channels
2. one BaSiC model per channel is fitted, all at the same time (lib/fit_basic.py
   subprocesses, spread over the available GPUs)
3. meanwhile, worker processes already read their first z-slab. Once the models
   are ready, they rescale and correct their slabs and write the 3D output chunks

Correcting is cheap compared to reading, so it is done on the CPU. Arithmetic and
sampled planes are the same as in the three separate rules.
"""

import json
import multiprocessing as mp
import os
import queue
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import zarr
from skimage.measure import block_reduce
from skimage.transform import resize

LIB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib")
sys.path.insert(0, os.path.join(LIB, ".."))
from lib.blaze_tif import BlazeTiff  # noqa: E402

with open(snakemake.input.metadata_json) as fp:
    metadata = json.load(fp)

p = snakemake.params
ome_dir = p.ome_dir
rescale = float(p.intensity_rescaling)
out_chunks = [int(c) for c in p.out_chunks]
z_slab = out_chunks[0]
prefactor = int(p.downsample)
n_workers = int(p.n_workers)
out_path = snakemake.output.zarr
model_root = Path(snakemake.output.model_dir)
model_root.mkdir(parents=True, exist_ok=True)
fit_tmp = model_root / "tmp"
fit_tmp.mkdir(exist_ok=True)

chunks = metadata["chunks"]
n_tiles, n_chans = len(chunks), len(metadata["channels"])
t_start = time.time()


def log(msg):
    print(f"[{time.time()-t_start:7.1f}s] {msg}", flush=True)


# ---------------------------------------------------------------- open tifs
with ThreadPoolExecutor(64) as ex:
    paths = {
        (i, c): os.path.join(ome_dir, metadata["tile_files"][str(t)][c])
        for i, t in enumerate(chunks)
        for c in range(n_chans)
    }
    readers = dict(zip(paths, ex.map(BlazeTiff, paths.values())))
nz, ny, nx = readers[(0, 0)].shape
for r in readers.values():
    assert r.shape == (nz, ny, nx), (r.path, r.shape)
log(f"opened {len(readers)} tifs, fast path: {sum(r.fast for r in readers.values())}")


def rescale_plane(plane):
    if rescale == 1.0:
        return plane
    return (plane * np.float32(rescale)).astype(np.uint16)


out = zarr.create_array(
    store=out_path,
    shape=(n_tiles, n_chans, nz, ny, nx),
    chunks=[1, 1] + out_chunks,
    dtype="uint16",
    compressors=zarr.codecs.BloscCodec(
        cname="lz4", clevel=5, shuffle=zarr.codecs.BloscShuffle.bitshuffle
    ),
    overwrite=True,
)

ctx = mp.get_context("fork")

# ---------------------------------------------------------- sample for BaSiC
rng = np.random.default_rng(0)
sample_idx = [(t, z) for t in range(n_tiles) for z in range(nz)]
if len(sample_idx) > int(p.max_n_images):
    sel = rng.choice(len(sample_idx), size=int(p.max_n_images), replace=False)
    sample_idx = [sample_idx[i] for i in sorted(sel)]


def load_sample(args):
    c, t, z = args
    im = rescale_plane(readers[(t, c)].read(z, z + 1)[0]).astype(np.float32)
    return block_reduce(im, (prefactor, prefactor), np.mean)


# interleave files, rather than having all processes read from the same file
order = [(c, k) for k in range(len(sample_idx)) for c in range(n_chans)]
order = [order[i] for i in np.random.default_rng(1).permutation(len(order))]
t0 = time.time()
sample_shape = block_reduce(np.zeros((ny, nx), np.float32), (prefactor,) * 2, np.mean).shape
samples_ = [np.empty((len(sample_idx),) + sample_shape, np.float32) for _ in range(n_chans)]
with ProcessPoolExecutor(n_workers, mp_context=ctx) as ex:
    results_ = ex.map(load_sample, [(c, *sample_idx[k]) for c, k in order], chunksize=8)
    for (c, k), im in zip(order, results_):
        samples_[c][k] = im
gb = len(order) * ny * nx * 2 / 1e9
log(f"read {len(order)} sample planes: {gb:.1f} GB in {time.time()-t0:.1f}s")


# --------------------------------------------- start streaming (workers fork)
def n_gpus():
    vis = os.environ.get("CUDA_VISIBLE_DEVICES")
    if vis is not None:
        return [v for v in vis.split(",") if v.strip() not in ("", "-1")]
    try:
        o = subprocess.run(["nvidia-smi", "-L"], capture_output=True, text=True)
        return [str(i) for i in range(sum(l.startswith("GPU ") for l in o.stdout.splitlines()))]
    except FileNotFoundError:
        return []


tasks = [
    (t, c, z0)
    for z0 in range(0, nz, z_slab)
    for t in range(n_tiles)
    for c in range(n_chans)
]
model_ready = ctx.Event()
flat_raw = ctx.RawArray("f", n_chans * ny * nx)
dark_raw = ctx.RawArray("f", n_chans * ny * nx)
flats = np.frombuffer(flat_raw, np.float32).reshape(n_chans, ny, nx)
darks = np.frombuffer(dark_raw, np.float32).reshape(n_chans, ny, nx)
next_task = ctx.Value("q", 0)
results = ctx.Queue()


def worker():
    try:
        arr = zarr.open_array(out_path, mode="r+")
        while True:
            with next_task.get_lock():
                i = next_task.value
                next_task.value += 1
            if i >= len(tasks):
                return
            t, c, z0 = tasks[i]
            z1 = min(z0 + z_slab, nz)
            tr = time.time()
            data = readers[(t, c)].read(z0, z1)
            tp = time.time()
            model_ready.wait()
            tc = time.time()
            for plane in data:  # plane by plane: no large float32 temporary
                im = rescale_plane(plane).astype(np.float32)
                im -= darks[c]
                im /= flats[c]
                np.clip(im, 0, 65535, out=im)
                plane[...] = im.astype(np.uint16)
            tw = time.time()
            arr[t, c, z0:z1] = data
            te = time.time()
            results.put((data.nbytes, tp - tr, tc - tp, tw - tc, te - tw))
            del data
    except BaseException as e:
        results.put(repr(e))
        raise


procs = [ctx.Process(target=worker) for _ in range(n_workers)]
for q in procs:
    q.start()
log(f"started {n_workers} workers, {len(tasks)} slabs of {z_slab} planes")

try:
    # ------------------------------------------------- fit, all channels at once
    t0 = time.time()
    with open(fit_tmp / "opts.json", "w") as fp:
        json.dump(
            {
                "device": p.device,
                "fitting_opts": dict(p.basic_opts),
                "full_image_shape": [ny, nx],
                "prefactor": prefactor,
            },
            fp,
        )
    stains = list(p.stains)
    gpus = n_gpus() if p.device != "cpu" else []
    model_dirs, fits = [], []
    for c in range(n_chans):
        npy = fit_tmp / f"chan{c}.npy"
        np.save(npy, samples_[c])
        model_dirs.append(model_root / f"stain-{stains[c]}")
        env = dict(os.environ)
        if gpus:
            env["CUDA_VISIBLE_DEVICES"] = gpus[c % len(gpus)]
        env["OMP_NUM_THREADS"] = "8"
        fits.append(
            subprocess.Popen(
                [sys.executable, os.path.join(LIB, "fit_basic.py"), str(npy),
                 str(model_dirs[c]), str(fit_tmp / "opts.json")],
                env=env,
            )
        )
    for f in fits:
        if f.wait() != 0:
            raise RuntimeError(f"BaSiC fit failed (exit code {f.returncode})")
    del samples_
    for c, model_dir in enumerate(model_dirs):
        profiles = np.load(model_dir / "profiles.npz")
        for dst, name in ((flats, "flatfield"), (darks, "darkfield")):
            prof = profiles[name].astype(np.float32)
            if prof.shape != (ny, nx):
                prof = resize(prof, (ny, nx), order=1, preserve_range=True)
            dst[c] = prof.astype(np.float32)
    model_ready.set()
    shutil.rmtree(fit_tmp)
    log(f"fitted {n_chans} channels in {time.time()-t0:.1f}s")

    # ---------------------------------------------------------- collect results
    total, parts = 0, np.zeros(4)
    t0 = time.time()
    for i in range(len(tasks)):
        while True:
            try:
                res = results.get(timeout=10)
                break
            except queue.Empty:  # e.g. worker killed by the OOM killer
                bad = [q.exitcode for q in procs if q.exitcode not in (None, 0)]
                if bad or not any(q.is_alive() for q in procs):
                    raise RuntimeError(f"workers died, exit codes {bad}")
        if isinstance(res, str):
            raise RuntimeError(f"worker failed: {res}")
        total += res[0]
        parts += res[1:]
        if i % max(1, len(tasks) // 20) == 0 or i == len(tasks) - 1:
            log(f"{i+1}/{len(tasks)} slabs, {total/1e9:.1f} GB")
    for q in procs:
        q.join()
        if q.exitcode != 0:
            raise RuntimeError(f"worker exit code {q.exitcode}")
finally:
    for q in procs:
        if q.is_alive():
            q.terminate()

dt = time.time() - t_start
log(
    f"DONE {total/1e9:.1f} GB in {dt:.1f}s ({total/1e9/dt:.2f} GB/s). Worker time, summed: "
    f"read {parts[0]:.0f}s, wait for model {parts[1]:.0f}s, correct {parts[2]:.0f}s, "
    f"compress+write {parts[3]:.0f}s"
)
