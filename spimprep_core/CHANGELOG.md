# Changelog

All notable changes to `spimprep-core` (the standalone `spimprep` CLI) are
listed here. Versions follow [semantic versioning](https://semver.org/); before
1.0, a minor version may change outputs or settings. Releases are tagged
`spimprep-core-v<version>` (see [RELEASING.md](RELEASING.md)).

## [0.1.0] - unreleased

First release of the standalone package.

### Added
- `spimprep` CLI (`run`, `import`, `flatfield`, `register`, `fuse`,
  `convert`, `config`) for tiled UltraMicroscope Blaze acquisitions on a
  single computer (Linux, macOS, Windows), without Snakemake (#78).
- Imaris (`.ims`) output in the ImarisConvert 11 layout, alone or next to the
  OME-Zarr; `spimprep convert` for existing OME-Zarr files (#90).
- Faster fusion: tile filter per output block, chunk cache and diagonal
  resampling (about 3x) (#91).
- Provenance: `WORK/qc/provenance.json` with version, git commit, package
  versions, host (CPUs, memory, GPUs, slurm job, container), input files and
  sizes, resolved config and per-step timings; the same record is stored in
  the OME-Zarr attributes (`spimprep`) and the `.ims` file
  (`DataSetInfo/SPIMprep`, `SPIMprep/provenance`). `WORK/config.yaml` names
  the version that wrote it (#87).
- Container image (Docker, Apptainer) with the GPU stack pinned for CUDA 12.x
  drivers (torch 2.5.1+cu124, cupy-cuda12x 13.6), and lock files for
  reproducible installs (#87).
