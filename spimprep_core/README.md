# spimprep-core

Standalone SPIMprep: turns a tiled UltraMicroscope Blaze acquisition (one
OME-TIFF z-stack per tile and channel) into a flatfield-corrected, stitched,
multiscale OME-Zarr and/or Imaris (`.ims`) file on a single computer. It needs no Snakemake, cluster or
cloud storage, and runs on Linux, macOS and Windows.

It uses the same methods as the Snakemake pipeline in this repository:

1. **import**: fast parallel reads of the Blaze z-stacks into a tile zarr.
2. **flatfield**: BaSiC (BaSiCPy 2) fit per channel, then applied to every tile.
3. **register**:
   - automatic registration-channel selection, scored on the tile overlaps;
   - registration with multiview-stitcher;
   - per-tile intensity gains from the registered overlaps.
4. **fuse**: chunked fusion into an OME-Zarr (NGFF 0.4) with a resolution
   pyramid, omero channel labels/colours and `xyz_orientation`.
5. **Imaris** (optional): the fused OME-Zarr is written to an `.ims` file with
   the layout of ImarisConvert 11 (chunks, gzip level, 2×2×2 mean pyramid,
   histograms, metadata, thumbnail).

## Install

Needs Python 3.10–3.12, because BaSiCPy 2.0 requires `scipy<1.13`.

The easiest way on any platform is [uv](https://docs.astral.sh/uv/), which also
installs a suitable Python. Install uv first:

- Windows (PowerShell): `powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"`
- macOS/Linux: `curl -LsSf https://astral.sh/uv/install.sh | sh`

Then install `spimprep`:

```
uv tool install --python 3.12 "git+https://github.com/khanlab/SPIMprep#subdirectory=spimprep_core"
spimprep --help
```

With pip, in a Python 3.10–3.12 environment:

```
pip install "git+https://github.com/khanlab/SPIMprep#subdirectory=spimprep_core"
```

On Linux, PyPI's torch includes CUDA (several GB). For a smaller CPU-only
install, add `--extra-index-url https://download.pytorch.org/whl/cpu` (pip) or
`--index https://download.pytorch.org/whl/cpu --index-strategy unsafe-best-match`
(uv). For GPU fusion on Linux with an NVIDIA GPU, install the `gpu` extra
(`spimprep-core[gpu]`, which adds cupy).

## Use

Run the whole pipeline:

```
spimprep run /path/to/blaze_folder sample.ome.zarr --channels Abeta PI Lectin
```

For an Imaris file give an `.ims` output; for both, add `--format` twice
(`sample` then gets both suffixes):

```
spimprep run /path/to/blaze_folder sample.ims --channels Abeta PI Lectin
spimprep run /path/to/blaze_folder sample --format ome_zarr --format imaris --channels Abeta PI Lectin
```

With Imaris output only, the fused OME-Zarr is written to the work directory
(`WORK/fused.ome.zarr`) and deleted once the `.ims` is written.
An existing OME-Zarr (`[t,]c,z,y,x`, uint16) can be converted with
`spimprep convert sample.ome.zarr sample.ims`.

Or run it step by step. The steps share a work directory:

```
spimprep import    /path/to/blaze_folder work --channels Abeta PI Lectin
spimprep flatfield work
spimprep register  work
spimprep fuse      work sample.ome.zarr   # or sample.ims, or --format ...
```

Useful options (see `spimprep <command> --help`):

| option | meaning |
|---|---|
| `-j N` | worker processes (default: all cores this process may use, e.g. a slurm allocation) |
| `--tiles-x I ..`, `--tiles-y J ..` | import only these tiles (indices as in the filenames) |
| `--rescale F` | intensity scaling on import (default 0.5) |
| `--no-flatfield` (run) | skip flatfield correction |
| `--reg-channel NAME\|INDEX` | registration channel (default: chosen automatically) |
| `--binning N` | registration binning (default 4) |
| `--no-gains` | no per-tile intensity equalisation |
| `--fusion-backend numpy\|cupy` | fusion on CPU or GPU (default: GPU if usable) |
| `--format ome_zarr\|imaris` | output format(s), repeatable (default: from the output suffix) |
| `--slab-z N` | `.ims`: z-planes per pass (memory ≈ N × Y × X × 2 bytes; default: the zarr chunk) |
| `--staging-dir DIR\|work` | `.ims`: write to local disk first, then copy (for outputs on network drives) |
| `--config FILE` | YAML settings file |
| `--set key=value` | any setting, e.g. `--set fusion.output_chunksize={z: 128, y: 256, x: 256}` |

`spimprep config` prints all settings and their defaults. Settings are applied
in this order, later ones winning:

1. packaged defaults;
2. `WORK/config.yaml`, which records the settings last used;
3. `--config` files;
4. flags.

### Quality control

`spimprep run` ends with a QC step: automatic checks written to
`WORK/qc/summary.json`, and an HTML report next to the output
(`sample_qc.html`). For a work directory from separate steps:

```
spimprep qc work                  # report: work/qc/report.html
spimprep qc work report.html --fused sample.ims
spimprep qc work --no-report --strict   # exit status 3 if a check is flagged
```

Each check is `pass`, `flag` (look at the result before using it) or `skip`
(its input is missing). `summary.json` has the overall `status`, the list of
flagged checks and, per check, the value, the limit and a message, for a
controller or a notification:

| check | flags when |
|---|---|
| `tiles_missing` | grid positions without a tile (inside the mosaic's rows × columns) |
| `tiles_empty` | a tile is (nearly) all zero in every channel |
| `channel_score` | the registration channel's overlap score or median NCC is low |
| `registration_pairs` | too few tile pairs pass the registration quality filter |
| `registration_residuals` | pairwise registrations disagree with the global solution (in-plane voxels) |
| `tile_displacement` | registration moved neighbours apart by a large fraction of their overlap |
| `gain_range` | a per-tile intensity gain is outside the range |
| `overlap_mismatch` | intensities still differ in the overlaps after the gains |
| `fused` | the fused output is missing |

The limits are under `qc.thresholds` (`spimprep config`; change them with
`--set qc.thresholds.min_pairs_kept=0.7`). The report shows the checks, step
timings, channel scores, flatfields, registration corrections, pair qualities
and residuals, tile gains, a fused overview and full-resolution crops around
seams, next to the same crop fused at the stage positions (`qc.seams`; needs
the tile zarr, so run it before `--clean-work` removes them; `spimprep run`
does).

### Work directory

| file | contents |
|---|---|
| `layout.json` | tiles, channels, stage positions (µm), voxel spacing |
| `raw.zarr` | imported tiles (tile, channel, z, y, x) |
| `flatfield/channel-NN/` | BaSiC models |
| `flatcorr.zarr` | corrected tiles (the registration/fusion input) |
| `affines.npz` | registration affine per tile (`tile_<i>`, 4×4, world zyx in µm) |
| `tilegains.npz` | per-tile intensity gains |
| `fused.ome.zarr` | fused image when only `.ims` output was asked for (deleted at the end) |
| `qc/` | per-step QC (`import.json`, `channelscores.json`, `registration.json`, `tilegains.json`, `fusionstats.json`, `timings.json`), `summary.json` (checks), `report.html` |

`--clean-work` (with `run`) deletes the two tile zarrs at the end.

### Python API

```python
from spimprep_core import config, pipeline
cfg = config.load(overrides={"import.channels": ["Abeta", "PI"], "workers": 8})
pipeline.run_all("blaze_folder", "sample.ome.zarr", cfg)
```

## Stitching backends

Registration and fusion go through `spimprep_core.stitching.StitchBackend`. A
backend gets a `TileSet` with:

- lazy tile arrays;
- world origins and spacing;
- channel names;
- optional intensity gains.

It returns per-tile 4×4 affines (`register`) or writes the OME-Zarr (`fuse`).
The multiview-stitcher implementation is in `stitching/mvstitcher.py`. Another
backend registers itself with `register_backend(name, factory)` and is chosen
with `--set registration.backend=name`.

## Platforms and performance

- Heavy steps use process pools, because zarr-python 3 does not scale with
  threads.
- On Linux the workers fork. On macOS and Windows they are spawned, so each
  worker gets its state once through the pool initializer.
- Fusion is slower with spawn: 174 s vs 37 s on a 2×2-tile test with 12
  workers. The pyramid levels pickle the downsampling function for every block.
- Blaze tiles are read with one sequential read per z-slab: `os.preadv` where
  available, seek + readinto on Windows.

## Not supported yet

- Blaze per-plane files (`..._xyz-Table Z####.ome.tif`).
- Single-tile acquisitions.
- Imaris input.

## Tests

```
pip install -e "spimprep_core[test]"
pytest spimprep_core/tests                 # synthetic data, ~2 min
spimprep_core/tests/regression/run_regression.sh BLAZE_DIR OUT_DIR   # vs Snakemake
```

`python -m spimprep_core.testing` writes synthetic Blaze data
(`synthetic OUT`). It also cuts small subsets of real acquisitions
(`subset SRC OUT --tiles-x .. --tiles-y .. --z Z0 Z1`).
