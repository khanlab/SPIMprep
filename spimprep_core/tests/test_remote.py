"""Remote (fsspec) source and outputs, with fsspec's in-memory filesystem."""

import json
import shutil
import zipfile
from pathlib import Path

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
    fs.pipe(f"{root}/measurementInfo.txt", b"settings")
    cfg = make_cfg(**{"import.subset_tiles_x": [0]})
    staged = remote.stage_source(f"memory://{root}", tmp_path, cfg)
    assert (staged / "measurementInfo.txt").read_bytes() == b"settings"
    names = sorted(p.name for p in staged.glob("*.tif"))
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
    a = json.loads((work / "layout.json").read_text())
    b = json.loads((w2 / "layout.json").read_text())
    assert Path(a.pop("source_dir")) == src.resolve()
    assert Path(b.pop("source_dir")) == (w2 / remote.STAGED_SOURCE).resolve()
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


def test_run_remote_and_reuse(synthetic, memfs, tmp_path, make_cfg):
    """`run` from and to remote folders: the run's small files stay in WORK
    (nothing is written next to a URL); a local rerun with --reuse from the
    remote tiles gives the same image."""
    src, _ = synthetic
    fs, root = memfs
    for p in sorted(src.iterdir()):
        fs.put_file(str(p), f"{root}/src/{p.name}")
    fs.pipe(f"{root}/src/measurementInfo.txt", b"settings")
    url = f"memory://{root}/out/a.ome.zarr"
    work = tmp_path / "work"
    pipeline.run_all(f"memory://{root}/src", url, make_cfg(), work=work)
    assert [p.name for p in tmp_path.iterdir()] == ["work"]
    assert (work / "measurementInfo.txt").read_bytes() == b"settings"
    assert (work / "qc" / "report.html").exists()
    assert "download" in json.loads((work / "qc" / "timings.json").read_text())

    out = tmp_path / "b.ome.zarr"
    pipeline.run_all(f"memory://{root}/src", out, make_cfg(), reuse=work)
    assert (tmp_path / "b_spimprep" / "measurementInfo.txt").exists()
    a = zarr.open_group(fsspec.get_mapper(url), mode="r")["0"][:]
    b = zarr.open_group(str(out), mode="r")["0"][:]
    np.testing.assert_array_equal(a, b)
