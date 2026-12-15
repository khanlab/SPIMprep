"""Remote (fsspec) source and outputs, with fsspec's in-memory filesystem."""

import shutil
import zipfile

import fsspec
import numpy as np
import pytest
import zarr

from spimprep_core import cli, pipeline
from spimprep_core.io import remote


@pytest.fixture
def memfs():
    fs = fsspec.filesystem("memory")
    root = "/spimprep-test"
    if fs.exists(root):
        fs.rm(root, recursive=True)
    yield fs, root
    if fs.exists(root):
        fs.rm(root, recursive=True)


def test_url_helpers():
    assert remote.is_remote("gs://bucket/a.ome.zarr")
    assert remote.is_remote("s3://bucket/a")
    assert not remote.is_remote("/data/a.ome.zarr")
    assert not remote.is_remote("local:///data/a")
    assert remote.local_path("local:///data/a") == "/data/a"
    assert remote.local_path("file:///data/a") == "/data/a"
    assert remote.is_zip("a.ome.zarr.zip")
    assert pipeline.output_paths("gs://b/a.ome.zarr") == {
        "ome_zarr": "gs://b/a.ome.zarr"
    }
    assert pipeline.output_paths("/x/a.ome.zarr.zip", ["ome_zarr"]) == {
        "ome_zarr": "/x/a.ome.zarr.zip"
    }
    with pytest.raises(ValueError):
        pipeline.output_paths("gs://b/a.ome.zarr", ["ome_zarr", "imaris"])
    with pytest.raises(ValueError):
        pipeline.default_work_dir("gs://b/a.ome.zarr")


def test_stage_source_subset_and_resume(synthetic, memfs, tmp_path, make_cfg):
    src, _ = synthetic
    fs, root = memfs
    for p in sorted(src.iterdir()):
        fs.put_file(str(p), f"{root}/{p.name}")
    fs.pipe(f"{root}/notes.txt", b"not a tile")
    cfg = make_cfg(**{"import.subset_tiles_x": [0]})
    staged = remote.stage_source(f"memory://{root}", tmp_path, cfg)
    names = sorted(p.name for p in staged.iterdir())
    want = sorted(
        p.name for p in src.iterdir() if "_Blaze[00 x" in p.name and p.suffix == ".tif"
    )
    assert names == want
    for n in names:
        assert (staged / n).read_bytes() == (src / n).read_bytes()
    # resume: an existing, complete file is not fetched again
    mtime = (staged / names[0]).stat().st_mtime_ns
    remote.stage_source(f"memory://{root}", tmp_path, cfg)
    assert (staged / names[0]).stat().st_mtime_ns == mtime


def test_import_and_fuse_remote(run_dirs, synthetic, memfs, tmp_path):
    """`spimprep import` from a remote folder gives the same layout; fusing to
    a remote URL and to a .ome.zarr.zip gives the same image as a local
    output."""
    src, _ = synthetic
    work, _, _ = run_dirs
    fs, root = memfs
    for p in sorted(src.iterdir()):
        fs.put_file(str(p), f"{root}/src/{p.name}")
    w2 = tmp_path / "work"
    args = ["--set", "import.mode=copy", "--set", "import.intensity_rescaling=1.0"]
    args += ["--channels", "Abeta", "PI", "-j", "2"]
    assert cli.main(["import", f"memory://{root}/src", str(w2), *args]) == 0
    a = (work / "layout.json").read_text().replace(str(src.resolve()), "SRC")
    b = (w2 / "layout.json").read_text()
    b = b.replace(str((w2 / remote.STAGED_SOURCE).resolve()), "SRC")
    assert a == b

    # fuse from a copy of the shared run (the fusion leaves WORK/fused.ome.zarr)
    w3 = tmp_path / "work3"
    shutil.copytree(work, w3)
    common = ["--set", "fusion.backend=numpy", "-j", "2"]
    # reference: a local output of the same work folder (earlier tests may
    # have left settings, e.g. a fusion ROI, in its config.yaml)
    local = tmp_path / "local.ome.zarr"
    assert cli.main(["fuse", str(w3), str(local), *common]) == 0
    ref = zarr.open_group(str(local), mode="r")["0"][:]
    url = f"memory://{root}/out/a.ome.zarr"
    assert cli.main(["fuse", str(w3), url, *common]) == 0
    up = zarr.open_group(fsspec.get_mapper(url), mode="r")["0"][:]
    np.testing.assert_array_equal(up, ref)
    assert (w3 / pipeline.FUSED_WORK_ZARR).exists()  # kept for the QC report

    zpath = tmp_path / "b.ome.zarr.zip"
    assert cli.main(["fuse", str(w3), str(zpath), *common]) == 0
    with zipfile.ZipFile(zpath) as zf:
        assert all(i.compress_type == zipfile.ZIP_STORED for i in zf.infolist())
        assert "zarr.json" in zf.namelist() or ".zattrs" in zf.namelist()
    store = zarr.storage.ZipStore(str(zpath), mode="r")
    np.testing.assert_array_equal(zarr.open_group(store, mode="r")["0"][:], ref)
