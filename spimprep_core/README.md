# spimprep-core

Standalone SPIMprep: turns a tiled UltraMicroscope Blaze acquisition (one
OME-TIFF z-stack per tile and channel) into a flatfield-corrected, stitched,
multiscale OME-Zarr and/or Imaris (`.ims`) file on a single computer. It needs no Snakemake, cluster or
cloud storage, and runs on Linux, macOS and Windows.

The Snakemake pipeline in this repository runs the same package for Blaze
acquisitions (one rule per `spimprep` step, see `workflow/rules/spimprep.smk`),
so there is one implementation of these steps:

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
(`spimprep-core[gpu]`, which adds cupy). For the GPU on Windows, see
[GPU on Windows](#gpu-on-windows).

### Pinned versions (recommended)

The commands above take the newest version of every dependency. For the
tested versions, install a release tag with its lock file
(`deploy/requirements-cpu.txt`, Python 3.12, CPU torch; Linux, macOS and
Windows):

```
uv tool install --python 3.12 ^
  --index https://download.pytorch.org/whl/cpu --index-strategy unsafe-best-match ^
  --with-requirements https://raw.githubusercontent.com/khanlab/SPIMprep/spimprep-core-v0.1.0/spimprep_core/deploy/requirements-cpu.txt ^
  "spimprep-core @ git+https://github.com/khanlab/SPIMprep@spimprep-core-v0.1.0#subdirectory=spimprep_core"
```

(`^` continues a line in the Windows command prompt; use `` ` `` in PowerShell
and `\` on macOS/Linux.) `uv tool upgrade spimprep-core` does not change a
pinned install; run the command again with the new tag instead.

### GPU on Windows

On Windows, PyPI's torch is CPU-only and the default install has no cupy, so
flatfield correction and fusion run on the CPU. For an NVIDIA GPU:

1. Install the [NVIDIA CUDA Toolkit](https://developer.nvidia.com/cuda-toolkit-archive),
   latest **12.8.x** (not 13: cupy-cuda12x needs CUDA 12). cupy finds the CUDA
   libraries (e.g. NVRTC) through the toolkit's `CUDA_PATH`. Check the driver
   with `nvidia-smi`; it must support CUDA 12.x.
2. Install spimprep with the `gpu` extra and a CUDA build of torch from
   PyTorch's index (Command Prompt; use `` ` `` instead of `^` in PowerShell):

   ```
   uv tool install --python 3.12 --reinstall ^
     --index https://download.pytorch.org/whl/cu124 --index-strategy unsafe-best-match ^
     --with "torch==2.6.0+cu124" ^
     "spimprep-core[gpu]==0.1.1"
   ```

   Pin torch with its `+cu124` suffix: with `unsafe-best-match`, uv would
   otherwise take the newer, CPU-only torch from PyPI. Use the latest
   spimprep-core version in place of `0.1.1`. Git is not needed.
3. Check that both GPU libraries work (PowerShell):

   ```
   & "$(uv tool dir)\spimprep-core\Scripts\python.exe" -c "import torch, cupy; print(torch.cuda.is_available()); print(cupy.arange(10).sum())"
   ```

   This prints `True` and `45`; the cupy line compiles a kernel, so it fails
   if the CUDA Toolkit is missing. Add `--fusion-backend cupy` to a run to
   make it fail rather than fall back to the CPU.

### Container (Linux, GPU)

The container has the GPU stack pinned for NVIDIA drivers with CUDA 12.x
(torch 2.5.1+cu124, cupy-cuda12x; `deploy/requirements-gpu-linux.txt`). It
also runs without a GPU.

```
docker run --gpus all -v /data:/data ghcr.io/khanlab/spimprep-core:0.1.0 \
    run /data/blaze /data/sample.ims --channels Abeta PI Lectin

apptainer build spimprep-core-0.1.0.sif docker://ghcr.io/khanlab/spimprep-core:0.1.0
apptainer run --nv -B /data spimprep-core-0.1.0.sif \
    run /data/blaze /data/sample.ims --channels Abeta PI Lectin
```

Without Docker, build the Apptainer image from `deploy/apptainer.def` (see the
comments there). Release notes are on the
[releases page](https://github.com/khanlab/SPIMprep/releases) (`spimprep-core-v*`);
release steps are in [RELEASING.md](RELEASING.md).

### Update

```
spimprep update            # update to the latest release
spimprep update --check    # only report whether there is one
spimprep update --dry-run  # print the command it would run
```

It looks up the latest release on PyPI and updates the way spimprep was
installed: `uv tool upgrade spimprep-core` for an unpinned uv install; for a
pinned one, the install command again with the new version and its lock file;
`pip install --upgrade` for pip (a pinned GPU install on Windows keeps the
CUDA build of torch; see [GPU on Windows](#gpu-on-windows)). In a container or a source checkout it prints
what to do instead. On Windows the update runs in a new window after
`spimprep` exits (Windows can't replace the files of a running program).

Commands also print a notice when a newer release exists. The check runs at
most once a day, in the background, and never delays a command; set
`SPIMPREP_NO_UPDATE_CHECK=1` to turn it off (e.g. on offline clusters).

The [SPIM QC install page](https://www.khanlab.ca/mind-spim-qc/install.html)
shows the install and update commands for each platform.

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
| `--allow-ome-positions` | without a usable `measurementInfo.txt`, use the tile positions in the OME metadata, which can be wrong ([more](#tile-positions)) |
| `--rescale F` | intensity scaling on import (default 1.0: as acquired) |
| `--no-flatfield` (run) | skip flatfield correction |
| `--reg-channel NAME\|INDEX` | registration channel (default: chosen automatically) |
| `--binning N` | registration binning (default 4) |
| `--no-gains` | no per-tile intensity equalisation |
| `--fusion-backend numpy\|cupy` | fusion on CPU or GPU (default: GPU if usable) |
| `--format ome_zarr\|imaris` | output format(s), repeatable (default: from the output suffix) |
| `--slab-z N` | `.ims`: z-planes per pass (memory ≈ N × Y × X × 2 bytes; default: the zarr chunk) |
| `--staging-dir DIR\|work` | `.ims`: write to local disk first, then copy (for outputs on network drives) |
| `--config FILE` | YAML settings file |
| `--reuse FOLDER` (run) | fuse again with the fits saved by an earlier run (see [Fusing again](#fusing-again-later)) |
| `--set key=value` | any setting, e.g. `--set fusion.output_chunksize={z: 128, y: 256, x: 256}` |

`spimprep config` prints all settings and their defaults. Settings are applied
in this order, later ones winning:

1. packaged defaults;
2. `WORK/config.yaml`, which records the settings last used;
3. `--config` files;
4. flags.

### Tile positions

The tile positions are read from `measurementInfo.txt`, which the acquisition
software writes next to the tiles, so copy it along with them. The positions in
the OME metadata of the TIFFs are not used: they hold a planned grid, and in some
scans the stage moved by another step (the first cases found claimed 80 px of
overlap where there were 8). If they differ, a warning says so, and
`qc/import.json` records both.

The run stops if `measurementInfo.txt` is missing or can't be read, or if its
number of steps or image size does not match the files. With
`--allow-ome-positions` (`import.positions_fallback: ome`) it then uses the OME
positions, warns at the start and the end, and flags `tile_positions_source` in
the QC. Check the seams and the size of such an output.

To process a folder that has only some tiles of a scan, name them with
`--tiles-x` and `--tiles-y`.

Tile pairs that overlap by less than `registration.min_overlap_px` (24) are not
registered, because such narrow strips give false matches: those tiles keep their
stage positions relative to each other. There are no tile gains across them
either. The QC flags such scans (`tile_overlap`).

### Files kept with the output

`spimprep run` keeps the small files of the run next to the output, in
`<output>_spimprep/` (`sample_spimprep/` for `sample.ims`), so they survive
when the work directory is on temporary storage:

| file | contents |
|---|---|
| `config.yaml` | all settings |
| `layout.json` | tile positions used, voxel spacing, channels, source files |
| `affines.npz` | registration transforms |
| `tilegains.npz` | per-tile intensity gains |
| `flatfield/channel-NN/` | BaSiC profiles and fit info |
| `measurementInfo.txt` | the acquisition settings and tile positions |
| `qc/*.json` | checks, residuals, statistics and [provenance](#provenance) |

It holds no image data. During the run the folder is called
`<output>_spimprep_incomplete` and is updated after every step; it gets its
final name when the run has finished. A run that failed or was killed
therefore leaves what it had under that name, and does not touch the files of
an earlier finished run. `--set save_run_files=false` turns this off. The
separate step commands don't write the folder; their files are in `WORK`.

#### Fusing again later

The folder and the raw tiles are enough to fuse again, without fitting the
flatfield, registration or gains:

```
spimprep run /path/to/blaze_folder sample_v2.ims --reuse sample_spimprep
```

The raw tiles may have moved, but must have the same file names and shape
(checked first). The saved settings are used, except those that depend on the
computer (workers, devices, staging folder), and `--config`, `--set` and flags
change them as usual. With unchanged settings the voxels are identical.
Settings of the skipped fits have no effect (a warning lists them). Tile
positions come from the saved `layout.json`, which the transforms belong to; if those differ
from the source's `measurementInfo.txt` (e.g. a run made before spimprep read that
file), the QC flags it.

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
| `tile_positions_source` | the tile positions are not from `measurementInfo.txt` (`--allow-ome-positions`), or a reused run has others than the source |
| `tile_overlap` | neighbouring tiles overlap by less than 24 px in x or y at the stage positions; the value is the smaller of the two, `details` has both |
| `tiles_missing` | grid positions without a tile (inside the mosaic's rows × columns) |
| `tiles_empty` | a tile is (nearly) all zero in every channel |
| `channel_score` | the registration channel's overlap score or median NCC is low |
| `registration_pairs` | too few tile pairs pass the registration quality filter |
| `registration_residuals` | pairwise registrations disagree with the global solution (in-plane voxels) |
| `tile_displacement` | registration moved neighbours apart by a large fraction of their overlap (the real one, from the tile positions) |
| `gain_range` | a per-tile intensity gain is outside the range |
| `overlap_mismatch` | intensities still differ in the overlaps after the gains |
| `fused` | the fused output is missing |

Image quality is measured on the raw tiles and written to
`qc/imagequality.json` (per channel) and the report. These numbers are for
comparing scans; they do not flag a check:

| measurement | what it is |
|---|---|
| `saturation` | fraction of voxels at the camera's maximum (`import.saturation_value`, 65535) before any correction, over all voxels, with the worst tile; per tile in `qc/import.json` |
| `clipping` | fraction of voxels that were not saturated but that the flatfield and tile gains push above 65535, estimated on `qc.image_quality.planes_per_tile` planes of each tile |
| `z_sharpness` | FWHM of small bright spots along z and in x-y (µm), as a profile over positions across x (the light-sheet direction), with the worst/best ratio, and within the tiles (`within_tile`: four parts of the tile width, for the tiles at low and at high x). The light sheet's focus should be at the middle of every tile: a z width that rises from one edge to the other means it is not. Includes the size of the spots: compare within a stain, not between stains |
| `channel_shift` | z, y, x shift (µm) of each channel from the registration channel: median over tiles, spread over tiles, per tile, and the match quality. A constant shift can be fixed after fusion, one that varies by tile can't be fixed as simply |
| `stripes` | `stripe_contrast`: contrast of stripes along x (±15°) relative to the local intensity, beyond what the tissue has in other directions; `detail_contrast`: that of the fine structure in the other directions, which destriping should not lower. Fibres, vessels and layers along x also count as stripes |

`source_max` and `source_max_voxels` give the highest raw value and how many
voxels have it: many voxels at a value below 65535 mean that the camera
saturates lower, so set `import.saturation_value` to it. SPIMquant and
mind-spim-qc report the saturated fraction of crops of the fused image, which
also contains clipped voxels and weighs overlaps differently, so the numbers
are close but not equal. `spimprep qc` keeps earlier measurements when the raw
tiles are gone, and `--set qc.image_quality.enabled=false` skips them.

The last three are measured on `qc.image_quality.blocks` blocks of tissue spread
over the sample, and have `measurable: false` with a `reason` when a channel has
too few usable structures. Definitions shared with other tools: the spot widths
are mind-spim-qc's (the same code ported, block size and spot criteria
included; SPIMquant's `puncta_fwhm` selects spots differently), on raw tiles
instead of the fused image and as a profile instead of two sides.
`detail_contrast` is not SPIMquant's `sharpness`, which hardly changes when an
image is smoothed across the stripes only.

The limits are under `qc.thresholds` (`spimprep config`; change them with
`--set qc.thresholds.min_pairs_kept=0.7`). The report shows the checks, step
timings, channel scores, flatfields, registration corrections, pair qualities
and residuals, tile gains, a fused overview and full-resolution crops around
seams, next to the same crop fused at the stage positions (`qc.seams`; needs
the tile zarr, so run it before `--clean-work` removes them; `spimprep run`
does).

### Progress events

`--events FILE` (on `run` and on each step) appends events to FILE as they
happen, one JSON object per line (NDJSON, flushed per line; `-` writes to
stdout), for scripts and controllers that follow a run:

```
{"t": "2026-12-11T13:42:47.686-05:00", "type": "step", "step": "import", "status": "start"}
{"t": "...", "type": "progress", "step": "import", "done": 3, "total": 12, "unit": "tile slabs"}
{"t": "...", "type": "log", "level": "INFO", "message": "imported 1.32 GB in 27.3s (0.05 GB/s)"}
{"t": "...", "type": "step", "step": "import", "status": "end", "seconds": 28.7}
...
{"t": "...", "type": "qc", "status": "flag", "n_flags": 1, "flags": ["registration_residuals"], "report": "..."}
{"t": "...", "type": "state", "state": "done"}
```

| type | fields |
|---|---|
| `step` | `step` (import, flatfield, register, fuse, imaris, qc, convert), `status` (`start`; `end` with `seconds`; `failed` with `error`) |
| `progress` | `step`, `done`, `total`, `unit`, and `stage` when a step has several parts (counts restart per stage) |
| `log` | `level`, `message`: the log lines (at the `-v` / `-q` level) |
| `qc` | `status`, `n_flags`, `flags`, `report` |
| `state` | `done`, or `failed` with `error`: the last event of each command |

Progress units: import, tile slabs (tile × channel × z-shard); flatfield,
channels (stages `sample` and `fit`) and tile slabs (`apply`, only with
`--write-corrected`); register, samples (`channel scoring`, `tile gains`) and
a single unit for `registration`; fuse, output blocks; imaris, z slabs (over
all channels). There is at most one progress event per 0.5 s per step and
stage, plus the last one (`done == total`). Pool workers write nothing:
progress is counted in the main process. Separate step commands can share one
file.

### Use from the browser

The [SPIM QC raw tiles page](https://www.khanlab.ca/mind-spim-qc/stitch.html)
can check an acquisition and stitch it with spimprep, through `spimprep serve`:
a small helper that runs on the computer with the data (it only listens on
127.0.0.1). Through it the page browses folders, reads tiles, checks an
acquisition with spimprep's own reader, and starts, follows and cancels
`spimprep run`s. Nothing is uploaded.

**1. Start the helper** in a terminal on the computer with the data:

```
$ spimprep serve
spimprep serve: listening on http://127.0.0.1:8765 (only this computer)
...
Open this link to connect (it holds this session's token; don't share it):
  https://www.khanlab.ca/mind-spim-qc/stitch.html#helper=127.0.0.1:8765&token=...
```

Open the link (`--open` opens it for you). The page shows "Helper: spimprep
… · N cores …" in its header. Keep the terminal open: closing it stops the
helper. Runs go on when the browser tab closes; open the link again to see
them. Ctrl+C asks before stopping active runs (they become `interrupted`);
queued runs are queued again the next time the helper starts.

**2. Allow local network access, once.** Browsers ask before a website may
talk to a program on your own computer. When asked, choose **Allow**. If it
was blocked, or the page says it can't reach the helper:

- Chrome: click the site-information icon at the left of the address bar,
  open **Site settings**, set **Local network access** to **Allow**, then
  reload.
- Edge: click the icon at the left of the address bar, open **Permissions
  for this site**, set **Local network access** to **Allow**, then reload.
- Firefox: click the permissions icon at the left of the address bar and
  remove the block on local network access (or allow it when asked), then
  reload.

Safari is not supported.

**Security.** Every request needs the token of that start (it is after `#` in
the link, so it never reaches the web server; every start makes a new one).
Only the listed sites may call the helper (`--allow-origin URL` adds one), and
the Host header must be loopback. Files are read-only; access is unrestricted
(all files you can read) unless `--root DIR` (repeatable) restricts it.

**Settings: `serve.yaml`.** Read system-wide (`/etc/spimprep/`,
`/Library/Application Support/spimprep/`, `%PROGRAMDATA%\spimprep\`), then per
user (`~/.config/spimprep/`, `~/Library/Application Support/spimprep/`,
`%APPDATA%\spimprep\`), then `--config FILE`, then flags.
`spimprep serve --print-config` shows the result and where each value came
from. For example:

```yaml
port: 8765            # the next free port up to 8775 is used if it's taken
roots: [D:\data, E:\]  # only these folders (default: all you can read)
max_runs: 1           # runs at a time; the rest wait in a queue
queue: manual         # queued runs wait for "Start queue" on the page (auto: start at once)
work_root: D:\work    # work folders go here (default: next to the output)
clean_work: true      # delete the intermediate zarrs at the end of a run
open_browser: true    # open the link when the helper starts
allow_origins: []     # extra sites (added to the built-in list)
site_url: https://www.khanlab.ca/mind-spim-qc/stitch.html
```

**The queue.** Runs use most of the computer, so by default (`queue: manual`)
the page only *adds* runs to the queue; they start when you press **Start
queue**, run one after another (`max_runs` at a time), and the queue pauses
again once it has run out. **Pause queue** lets the running run finish and
starts no new one. Runs queued again after a restart of the helper also wait
for a start. `--queue auto` (or `queue: auto`) starts runs as soon as they are
queued.

**Work folders.** A run's work folder holds about 0.9× the raw size while it
runs. `--work-root DIR` (or `work_root:`) puts every run's work folder in DIR
(`DIR/<output name>_work`), e.g. a fast local disk when the output goes to a
network drive; the page shows it and can change it per run. By default the
large intermediate zarrs are deleted at the end of a run (`--keep-work` or
`clean_work: false` keeps them); the QC report and the small files stay.

**Runs.** Each is a `spimprep run ... --events FILE` subprocess (no shell) of
the same Python as the helper; the page shows the queue, the current step and
progress, the log, the QC result and report, and opens the output in the
viewer. Records, events and output logs are kept per run in
`~/.local/state/spimprep/runs/<id>/` (`~/Library/Application Support/spimprep/runs/`,
`%LOCALAPPDATA%\spimprep\runs\`).

**Updates.** When a newer spimprep exists, the page offers to update it (not
while runs are queued or running). The helper runs `spimprep update` and then
exits; start `spimprep serve` again and open its new link. On Windows the
update runs in a new window once the helper has exited.

**On a remote workstation** (e.g. a lab computer next to the microscope, from
your laptop): run the helper there and forward its port over ssh, then open
the printed link on your laptop:

```
ssh -L 8765:127.0.0.1:8765 workstation   # then, in that session:
spimprep serve
```

If port 8765 is taken on either side, use another one on both
(`spimprep serve --port 8766`, `ssh -L 8766:127.0.0.1:8766 ...`) so the link
matches.

The API is in [docs/helper-api.md](docs/helper-api.md).

### Work directory

| file | contents |
|---|---|
| `layout.json` | tiles, channels, stage positions (µm), voxel spacing |
| `raw.zarr` | imported tiles (tile, channel, z, y, x); sharded: 256³ shards (`import.shard_zyx`) of 16-plane chunks (`import.chunk_z`) |
| `flatfield/channel-NN/` | BaSiC models; applied to `raw.zarr` on read by every later step |
| `flatcorr.zarr` | corrected tiles, only with `flatfield.write_corrected` (`--write-corrected`) |
| `affines.npz` | registration affine per tile (`tile_<i>`, 4×4, world zyx in µm) |
| `tilegains.npz` | per-tile intensity gains |
| `measurementInfo.txt` | copy of the source's, if it has one |
| `fused.ome.zarr` | fused image when only `.ims` output was asked for (deleted at the end) |
| `qc/` | per-step QC (`import.json`, `channelscores.json`, `registration.json`, `tilegains.json`, `fusionstats.json`, `timings.json`), `imagequality.json`, `summary.json` (checks), `report.html`, `provenance.json` |

`--clean-work` (with `run`) deletes the tile zarr(s) at the end.

### Provenance

`qc/provenance.json` records, for every step (`import` starts a new record):

- the `spimprep-core` version and git commit, and the versions of the main
  packages (numpy, zarr, torch, basicpy, multiview-stitcher, cupy, ...);
- the host: CPUs (all and usable), memory, GPUs and driver, slurm job id,
  container;
- start and end times, duration and the command line.

It also has the input files with their sizes and the resolved config. The
outputs carry the same record:

- OME-Zarr: the `spimprep` root attribute;
- `.ims`: the `SPIMprep/provenance` dataset (JSON), with a short summary in
  `DataSetInfo/SPIMprep`, which Imaris shows with the image properties.

`spimprep_core.io.omezarr.read_provenance(path)` and
`spimprep_core.io.imaris.read_provenance(path)` read it back.
`WORK/config.yaml` starts with the version that wrote it.

### Python API

```python
from spimprep_core import config, pipeline
cfg = config.load(overrides={"import.channels": ["Abeta", "PI"], "workers": 8})
pipeline.run_all("blaze_folder", "sample.ome.zarr", cfg)
```

## Watch a Blaze drop folder

On Linux or macOS, install `rsync` and create separate inbox and output
directories. Give each acquisition a unique folder, for example
`inbox/Mouse01/`, with `measurementInfo.txt` and all its tile stacks.
Keep finished inputs unchanged. The worker needs read access to the
inbox and its own writable scratch and output directories.

Save this as `watch.yaml`. Relative paths start at the YAML file.

```yaml
inbox: inbox
output: results
scratch: scratch
channels: [Abeta, CD31, Iba1]  # in C00, C01, C02 order
formats: [ome_zarr]            # and/or imaris
backend: local
stable_seconds: 300
poll_seconds: 30
# marker: READY
# webhook_env: SPIMPREP_SLACK_URL
```

Run `spimprep watch watch.yaml` continuously, or schedule
`spimprep watch watch.yaml --once` with the [Linux startup timer](deploy/systemd/README.md).
Each poll remembers file sizes and modification times for the next poll.
A marker written last by the acquisition software replaces the stability
wait. Either way, the watcher checks the full tile grid, channels and
stack dimensions before starting `spimprep run`'s pipeline.

For Slurm, set `backend: slurm` and supply site options as a list, e.g.
`sbatch: [--cpus-per-task=8, --mem=32G, --time=02:00:00]`. Size these for
your data. The worker needs the same Python environment, YAML and shared
paths as the submitter. Verify cross-host `flock` and atomic directory
rename on the share. The worker checks estimated free space on local
scratch and the output share before processing. Estimates depend on
compression and do not reserve space.

For `Mouse01`, see `results/.spimprep/Mouse01/`:

- `status.json` records the state, missing stacks, job ID, version and timings.
- `events.ndjson` uses the same progress events as `spimprep run --events`.
- `notification.json` holds the latest completion or failure message. Set
  the named webhook variable on the controller and worker for Slack delivery.
  The link assumes the same filesystem paths on the reading computer.

A worker copies into a hidden directory with `rsync`, writes `COMPLETE` last
and renames the directory to `results/Mouse01/`. Interrupted transfers
get two more attempts after 30 and 60 seconds. `done` means the files are
available. Read `QC.html` for image quality.

After fixing a failure, run `spimprep watch watch.yaml --retry Mouse01`.
A new poll detects interrupted workers. A retry can reuse completed steps
when the input, settings and version match and the original scratch files
are still accessible. A different node may start afresh. Successful jobs
remove their scratch directory unless `keep_scratch: true` is set.
Never reuse a published folder name.

The controller checks queued jobs with `sacct`. An unknown outcome leaves
the job queued. If submission stopped before the job ID was saved, check
Slurm for `spim-<token>` using the token in the status file. Only after
confirming no job is pending or running, stop polling, set that scan's
status to `failed`, and retry.

### Try a real acquisition locally

In an empty directory with the YAML above, set `stable_seconds: 2` and
append the following settings for the small overlaps in the
[public mouse brain crop](https://doi.org/10.5281/zenodo.25588129).

```yaml
pipeline:
  workers: 2
  flatfield: {device: cpu}
  registration:
    registration_binning: {z: 1, y: 1, x: 1}
    n_parallel_pairwise_regs: 2
  fusion: {n_workers: 2}
```

Download the two archives named below from that record. In the same
environment as `spimprep`, run

```sh
mkdir inbox results
unzip -q spim-crop-3um_tiles.zip
mv spim-crop-3um_tiles/tiles inbox/Crop
unzip -q spim-crop-3um.ozx -d ref.zarr
spimprep watch watch.yaml --once
sleep 3
spimprep watch watch.yaml --once
test -f results/Crop/COMPLETE
python -m spimprep_core.compare ref.zarr results/Crop/image.ome.zarr --slab-mb 48
```

Check the shape, voxel spacing, origin and per-channel correlation, then
open `results/Crop/QC.html`. Another poll should skip the completed scan.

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

## Cloud storage and zipped output

The input of `spimprep import` / `spimprep run` can be a `gs://` or `s3://`
folder: the Blaze z-stacks of the selected tiles are downloaded into
`WORK/source` first (an interrupted download resumes), then imported from there.
The OME-Zarr output can be a `gs://` / `s3://` URL or end in `.ome.zarr.zip`:
fusion writes `WORK/fused.ome.zarr`, which is then uploaded or zipped (stored,
not recompressed) and kept in the work folder for the QC report. Install the
filesystem package for the protocol (`pip install "spimprep-core[remote]"`:
gcsfs, s3fs); credentials come from the usual places
(`GOOGLE_APPLICATION_CREDENTIALS`, `AWS_PROFILE`, ...).

## Not supported yet

- Blaze per-plane files (`..._xyz-Table Z####.ome.tif`).
- Single-tile acquisitions.
- Imaris input.

## Tests

```
pip install -e "spimprep_core[test]"
pytest spimprep_core/tests                 # synthetic data, ~2 min
spimprep_core/tests/regression/run_regression.sh BLAZE_DIR OUT_DIR   # Snakemake vs spimprep run
```

`python -m spimprep_core.testing` writes synthetic Blaze data
(`synthetic OUT`). It also cuts small subsets of real acquisitions
(`subset SRC OUT --tiles-x .. --tiles-y .. --z Z0 Z1`; import those with the same
`--tiles-x` and `--tiles-y`).
