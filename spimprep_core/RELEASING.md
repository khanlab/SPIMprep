# Releasing spimprep-core

Releases work as in khanlab/snakebids: a workflow you start by hand publishes
the release that release-drafter has drafted, and the version comes from the
git tag.

- **Version:** [hatch-vcs](https://github.com/ofek/hatch-vcs) takes it from
  the newest `spimprep-core-v<version>` tag (the repository's other tags belong
  to the Snakemake pipeline). Nothing in the source holds a version number.
  Builds between releases get versions like `0.1.1.dev3+g1234abc`.
- **Release notes:** release-drafter collects the merged PRs that change
  `spimprep_core/` (`.github/release-drafter-spimprep-core.yml`). The PR
  labels set the next version: `enhancement` or `breaking` bump the minor
  version, anything else the patch version. Add `skip_changelog` to leave a PR
  out of the notes.

## Steps

1. If dependencies changed, update the lock files (see below) and run the tests.
2. On GitHub: Actions → **spimprep-core release** → Run workflow, on `main`.
   Leave *version* empty to use the version from the PR labels, or enter one
   (e.g. `0.1.0` for the first release).
3. The workflow then:
   - publishes the release with tag `spimprep-core-v<version>`;
   - builds the wheel and sdist, checks their version, attaches them and the
     lock files to the release, and uploads them to PyPI;
   - builds the container and pushes `ghcr.io/khanlab/spimprep-core:<version>`
     and `:latest`.
4. On the cluster, make the Apptainer image from the pushed container:

   ```
   apptainer build spimprep-core-0.1.0.sif docker://ghcr.io/khanlab/spimprep-core:0.1.0
   ```

   or build it without Docker from `deploy/apptainer.def` (see the comments
   there).

If a job after the release fails (PyPI, container), fix the cause and re-run
the failed jobs. Delete the release and its tag only if the release itself
must change.

## One-time setup

- PyPI: a (pending) trusted publisher for project `spimprep-core`, owner
  `khanlab`, repository `SPIMprep`, workflow `spimprep_core_release.yml`,
  environment `pypi`.
- GitHub: an environment named `pypi` (Settings → Environments).
- After the first container push, make the `spimprep-core` package public
  (organisation → Packages → spimprep-core → Package settings).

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
before releasing.
