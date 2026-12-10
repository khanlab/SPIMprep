# Releasing spimprep-core

The version lives in `src/spimprep_core/__init__.py` (`__version__`);
`pyproject.toml` reads it from there. Tags are `spimprep-core-v<version>`, so
they do not clash with the Snakemake pipeline's tags.

## Steps

1. Update the lock files if dependencies changed (see below), and run the tests.
2. In `CHANGELOG.md`, give the version's section its date
   (`## [0.1.0] - 2026-12-15`). Set `__version__` to the same version.
3. Merge to `main`, then tag that commit and push the tag:

   ```
   git tag spimprep-core-v0.1.0
   git push origin spimprep-core-v0.1.0
   ```

4. The `spimprep-core release` workflow then:
   - checks that the tag, `__version__` and a `CHANGELOG.md` section agree;
   - builds the wheel and sdist;
   - builds the container and pushes `ghcr.io/khanlab/spimprep-core:<version>`
     and `:latest`;
   - creates the GitHub release with the changelog section, the wheel, the
     sdist and the lock files;
   - uploads to PyPI only if the repository variable `PYPI_PUBLISH` is
     `true`. That needs a PyPI project with this repository and workflow
     (`spimprep_core_release.yml`, environment `pypi`) as a trusted publisher.
5. On the cluster, make the Apptainer image from the pushed container:

   ```
   apptainer build spimprep-core-0.1.0.sif docker://ghcr.io/khanlab/spimprep-core:0.1.0
   ```

   or build it without Docker from the def file (see `deploy/apptainer.def`).
6. Set `__version__` to the next development version (e.g. `0.2.0.dev0`) and
   start its changelog section (`## [0.2.0] - unreleased`).

## Lock files

`deploy/requirements-gpu-linux.txt` pins every package, with hashes, for the
container (Linux x86_64, Python 3.12). The GPU stack is fixed in
`deploy/constraints-gpu.txt`: NVIDIA driver 570 supports CUDA up to 12.8, so
torch must be a CUDA 12.x build (`+cu124`) and cupy `cupy-cuda12x`. The CUDA 13
torch builds now on PyPI do not run on that driver.

`deploy/requirements-cpu.txt` pins the CPU install on Linux, macOS and Windows
(Python 3.12, CPU torch); CI installs it on all three.

Regenerate both after changing dependencies in `pyproject.toml`:

```
cd spimprep_core
uv pip compile pyproject.toml --extra gpu --python-version 3.12 \
  --python-platform x86_64-manylinux_2_28 \
  --extra-index-url https://download.pytorch.org/whl/cu124 \
  --index-strategy unsafe-best-match -c deploy/constraints-gpu.txt \
  --generate-hashes --emit-index-url -o deploy/requirements-gpu-linux.txt
uv pip compile pyproject.toml --universal --python-version 3.12 \
  --extra-index-url https://download.pytorch.org/whl/cpu \
  --index-strategy unsafe-best-match --emit-index-url \
  -o deploy/requirements-cpu.txt
```

To move to a newer GPU stack, change `deploy/constraints-gpu.txt` (keep it to
CUDA 12.x until the cluster driver is ≥ 580), rebuild the image and run the
GPU smoke test (subset run, compared with the previous output) on a GPU node
before tagging.
