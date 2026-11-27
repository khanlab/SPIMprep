# GPU stitching / flatfield benchmarks (branch `gpu-mvstitcher-basicpy2`)

Test dataset: UltraMicroscope Blaze, 4x, `261111_a_as316f1 ... 4x1_15-33-22`
(4 x 20 tiles, 3 channels, each tile 2587 x 2560 x 434 uint16, one 5.76 GB OME-TIFF per tile+channel, 1.2 TB total, on NFS).
Subset used for the full run: all 4 rows x columns 07-12 = **24 tiles, 72 files, 414 GB**
(`config_test.yml`). Node: 128 cores, 503 GB RAM, 1x NVIDIA L40S (46 GB), local NVMe scratch.

Software: multiview-stitcher 0.1.64 (`[gpu-cuda12]`, cupy-cuda12x 13.6), BaSiCPy 2.0.0 (torch 2.11+cu128), zarr 3.1.5, dask 2026.11.

## 1. Reading the Blaze TIFFs

| | open (graph build) | read 32 planes x 3 ch |
|---|---|---|
| old: `tifffile.imread(C00, aszarr=True)` + dask (as in `tif_to_zarr.py`) | **204 s per tile** | 93 s (2 MB/s), dask chunks `(1,1,9,434)` |
| new: `workflow/lib/blaze_tif.py` (`BlazeTiff`) | **0.1 s per tile** | 0.53 s (400 MB/s) |

Why: the OME-XML links C00/C01/C02 into one multi-file CZYX series, and tifffile walks every IFD
(2587 per file, ~1 small random read each) in all three files to build it - ~50 s/file over NFS,
done serially while building the graph (~3 h of metadata reads for 80 tiles). The pages are uncompressed,
contiguous and at a constant stride (data, then IFD), so `BlazeTiff` reads 2 IFDs, infers the stride,
validates it against IFDs at 1/3, 2/3 and the last page, and then reads any z-slab with one `pread`.
Output is bit-identical to tifffile (checked). Falls back to tifffile if the layout is irregular.

## 2. Parallelism: zarr-python 3 does not scale with threads

| zarr write test (32 x 256-plane slabs) | GB/s |
|---|---|
| 1 thread | 0.32 |
| 16 threads | 0.29 |
| **16 processes** | **3.74** |

Reads plateau at ~1.6 GB/s regardless of thread count. zarr-python 3 routes chunk I/O + codecs through one
event loop per process, so thread pools (and dask's threaded scheduler) are effectively serial for zarr I/O.
All steps now use process pools (fork) where each worker opens its own zarr handle:

| step (24 tiles, 414 GB) | threads | processes |
|---|---|---|
| import (NFS -> local zarr) | 0.36-0.41 GB/s | **0.71 GB/s** (~NFS limit; `bench_import.py`) |
| BaSiC apply | 0.23 GB/s | **3.8 GB/s** (108 s total) |

## 3. BaSiC (BaSiCPy 2.0, torch)

5000 sampled planes (640 x 109 after 4x block-mean), fit time: **GPU 8-10 s vs CPU 56-60 s (~6x)**;
GPU/CPU flatfields agree to 3e-4.
**Warning:** `get_darkfield: True` (previous default) diverges to an all-NaN flatfield with BaSiCPy 2 on this
data (CPU and GPU), which silently zeroed the corrected images (NaN -> uint16 0). Default is now
`get_darkfield: False`; the fit script refits without darkfield if the result is non-finite and errors otherwise.

## 4. Fusion: CPU vs GPU (multiview-stitcher `fuse(..., backend=..., output_zarr_url=...)`)

Benchmark region: CD31 channel, 256 z-planes x full 10000 x 2204 (5.64 Gvox), 256^3 output chunks,
sub-pixel affines (forces interpolation), `bench_fusion.py`.

| backend | workers | Mvox/s | s |
|---|---|---|---|
| numpy, 32 threads (~ previous script) | 32 thr | 10.4 | 540 |
| numpy, processes | 64 | 112.6 | 50 |
| numpy, processes | 128 | 107.4 | 53 |
| cupy, processes | 4 | 31.6 | 179 |
| cupy, processes | 16 | 92.6 | 61 |
| cupy, processes (pool per batch) | 32 | 124.0 | 46 |
| **cupy, processes (persistent pool)** | **24-32** | **145-149** | **38-39** |
| cupy, processes | 64 | OOM (46 GB) | - |

- GPU vs previous threaded CPU fusion: **~14x**. GPU vs best CPU (64 processes on 128 cores): **~1.3x**,
  using ~28 cores instead of ~70.
- GPU utilisation stays at 15-50%: fusion of translation-only tiles is bound by reading/decompressing input
  chunks and writing output, not by resampling.
- GPU and CPU outputs: max abs diff 1 grey level, on 0.001% of voxels.

Full run (all 3 channels, 2587 x 10000 x 2204 x 3 = 171 Gvox, + pyramid): 49 min with the per-batch pool
version (~58 Mvox/s; an import benchmark was running concurrently for part of it). With the persistent pool
it should be ~20-25 min.

## 5. Full pipeline timings (24 tiles, Snakemake)

| rule | time |
|---|---|
| blaze_to_metadata | 0.7 s (was minutes: series parse) |
| blaze_tif_to_zarr (414 GB, threads version) | 17 min (processes: ~10 min expected) |
| fit_basic_flatfield_corr (x3, GPU) | 26-38 s each |
| apply_basic_flatfield_corr | 1 min 55 s |
| mvstitcher_registration | 35 min (binning 2, 8 parallel pairs); 70 s possible, see below |
| mvstitcher_fusion (GPU) | 49 min |

Registration: 35/38 pairs used, quality 0.88-1.0, corrections up to ~36 um in y and a few um/column drift in x.

### Registration speed (`reg_binning_test.py`, 24 tiles, 38 pairs, full z)

| binning | n_parallel_pairwise_regs | time |
|---|---|---|
| 2 | 8 (previous default) | 35 min (pipeline run) |
| 2 | 38 (all pairs) | 11.6 min |
| 4 | 38 (all pairs) | **70 s** |

Binning 4 vs pipeline binning-2 result, after removing the common (gauge) offset: median 2.1 um (~1 px)
difference per tile; the one outlier (tile 2, ~14 um) is a tile whose edges were quality-filtered in the
pipeline run (left at identity), but registered at binning 4. Default `n_parallel_pairwise_regs` is now 64;
`registration_binning` 4 is a good fast option for 4x data.

## QC figures (`qc/`)

- `fused_slice.png` - level-2 z-slice of all 3 fused channels
- `seam_crops.png` - full-res crops across tile seams (vessels continuous)
- `basic_profiles.png`, `flatfield_profiles_raw_vs_corr.png`
- registration pairwise/groupwise summary plots

Note: all tiles show a sharp intensity line at x~130 px (tile column) in all channels - likely the
left/right light-sheet blending seam; BaSiC's smooth flatfield does not remove it.

## Not done / next steps

- Imaris comparison: the `.ims` files in `raw/ims_4x/` are not readable as HDF5 (no HDF5 signature anywhere
  in the first 64 MB; high-entropy bytes, same `9b7a3800` header on all three) - they look encrypted
  (e.g. copied off a BitLocker/EFS Windows drive). Need a readable copy.
- Consider making `registration_binning: 4` the default for 4x data (see above).
- `ome_zarr_to_nii` (zarrnii) not tested in this env.
- pixi env does not contain the GPU stack; conda envs (`workflow/envs/*.yml`) were updated, but this run used a
  single uv venv (see below) with `snakemake` run without `--use-conda`.

## Reproduce

```bash
uv venv -p 3.12 venv && source venv/bin/activate
uv pip install "multiview-stitcher[gpu-cuda12]==0.1.64" "basicpy==2.0.0" tifffile "zarr>=3" dask distributed \
  ngff-zarr h5py hdf5plugin scikit-image matplotlib xmltodict imagecodecs \
  "snakemake>=9.5.1,<10" "snakebids>=0.14.0,<0.15" "universal-pathlib>=0.2.6,<0.3" pandas "markdown-it-py<4" "docutils<0.22"
uv pip install torch --index-url https://download.pytorch.org/whl/cu128 --reinstall-package torch  # match driver CUDA 12.8
snakemake --cores 128 --configfile config/config.yml testing/gpu_benchmarks/config_test.yml \
  --config samples=testing/gpu_benchmarks/samples.tsv root=<out>/bids work=<out>/work <out>/bids/sub-as316f1/micr/sub-as316f1_sample-brain_acq-blaze4x_SPIM.ome.zarr
```
