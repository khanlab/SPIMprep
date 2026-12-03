# Blaze TIFF import benchmarks (3 Dec 2026)

Data: 240 TIFFs on NFS, 1.34 TB (80 tiles x 3 channels). Machine: 128 CPU threads, 2x L40S,
125 GB job memory limit. The scripts here have paths of that session hard-coded.

## What limits speed

| Test | Speed |
|---|---|
| NFS read, 16 to 128 processes, spread over many files | 0.5-0.6 GB/s |
| NFS read, many processes in the same few files | 0.2-0.3 GB/s |
| NFS read of data the server had just read | 1.0 GB/s |
| NFS read of scattered single planes | 0.2 GB/s |
| Local disk write | about 6 GB/s |

The old import kept about 6 of 128 CPU threads busy. NFS is the limit, not the CPU, GPU or local disk.

## Single-pass rule (`blaze_tif_to_flatcorr_zarr`)

Full dataset: **36 min 53 s** (0.60 GB/s), 48 workers. Sampling 28.5 s, fit 11.3 s, rest streaming.

- 4 tiles, 5000 samples: all 33 billion voxels identical to the three separate rules.
- Full run: 240 planes (one per file) recomputed with the same reader and models: all identical.
- The 4-tile run with 5000 samples took 193 s, versus 183 s for the separate rules.

## Full dataset: old steps vs single pass

One run each, one after the other (single pass first), so server load may differ.

| | Separate rules (5000 samples) | Single pass (1000 samples) |
|---|---|---|
| Total (Snakemake) | 41 min 21 s | **36 min 56 s** |
| Import | 33 min 43 s (0.66 GB/s) | - |
| Fit, 3 channels at the same time | 44 s | 11 s |
| Apply | 6 min 53 s | - |
| Average speed including sampling and fit | - | 0.60 GB/s |
| Local disk | 495 GB raw + 545 GB corrected | 545 GB corrected |

The old import alone read slightly faster (128 parallel reads) than the new step (48).
Read tests of 256-plane slabs show no clear gain from more readers:
48: 0.64, 0.66 GB/s; 96: 0.65, 0.63 GB/s; 128: 0.67 GB/s (one test).

## Number of sampled planes

1000 vs 5000 per channel: flatfield differs by 0.17% or less for 99% of pixels. The 1000 were drawn
from the same 5000; two separate draws of 1000 agree within 0.22%. Sampling: about 30 s vs 150 s.

## Not tested

- GCS input (the dry run stops on a missing input file, with streaming on or off).
- Registration and fusion using the new output.
- Automatic creation of the conda environment (a separate venv was used).
