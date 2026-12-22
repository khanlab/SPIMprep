"""The run's small files kept next to the output (<output>_spimprep/), and
fusing again from them and the raw tiles (`run --reuse`)."""

import json
import shutil

import numpy as np
import pytest
import yaml
import zarr

from spimprep_core import cli, pipeline, runfiles
from spimprep_core.steps import flatfield as flatfield_step

FILES = {
    "config.yaml",
    "layout.json",
    "affines.npz",
    "tilegains.npz",
    "measurementInfo.txt",
    "flatfield/channel-00/profiles.npz",
    "flatfield/channel-00/fit_info.json",
    "flatfield/channel-01/profiles.npz",
    "qc/import.json",
    "qc/registration.json",
    "qc/tilegains.json",
    "qc/provenance.json",
    "qc/fusionstats.json",
    "qc/summary.json",
}


def _names(folder) -> set:
    return {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}


def _assert_same_zarr(a, b):
    a, b = zarr.open_group(str(a), mode="r"), zarr.open_group(str(b), mode="r")
    levels = sorted(a.array_keys())
    assert levels and levels == sorted(b.array_keys())
    for level in levels:
        np.testing.assert_array_equal(a[level][:], b[level][:], err_msg=level)


@pytest.fixture(scope="module")
def first(synthetic, tmp_path_factory):
    """A finished run whose work directory is gone, as in a batch job."""
    from conftest import small_cfg

    root = tmp_path_factory.mktemp("first")
    src = root / "raw"
    shutil.copytree(synthetic[0], src)
    pipeline.run_all(
        src,
        root / "out",
        small_cfg(),
        work=root / "tmp" / "work",
        formats=["ome_zarr", "imaris"],
    )
    shutil.rmtree(root / "tmp")
    return root


def _no_fits(monkeypatch):
    def fail(*a, **k):
        raise AssertionError("fitted again")

    monkeypatch.setattr(flatfield_step, "fit", fail)
    monkeypatch.setattr(pipeline, "register_step", fail)


def test_saved_next_to_the_output(first):
    folder = first / "out_spimprep"
    names = _names(folder)
    assert FILES <= names
    # only small files: no tiles, fused image or BaSiC samples
    assert not [n for n in names if ".zarr" in n or n.endswith((".npy", ".ims"))]
    assert not (first / "out_spimprep_incomplete").exists()
    info = "measurementInfo.txt"
    assert (folder / info).read_bytes() == (first / "raw" / info).read_bytes()


@pytest.mark.parametrize("name", ["b.ims", "b.ome.zarr"])
def test_folder_name(tmp_path, name):
    assert pipeline.run_files_dir(tmp_path / name) == tmp_path / "b_spimprep"


def test_reuse_gives_identical_voxels(first, tmp_path, monkeypatch):
    """Fusing from the saved folder and moved raw tiles, through the CLI: no
    fits, the same voxels in both formats."""
    h5py = pytest.importorskip("h5py")
    _no_fits(monkeypatch)
    moved = tmp_path / "elsewhere" / "tiles"
    shutil.copytree(first / "raw", moved)
    (moved / "measurementInfo.txt").unlink()  # then the saved copy is used
    args = ["run", str(moved), str(tmp_path / "again")]
    args += ["--reuse", str(first / "out_spimprep"), "-j", "4"]
    args += ["--format", "ome_zarr", "--format", "imaris"]
    assert cli.main(args) == 0
    _assert_same_zarr(first / "out.ome.zarr", tmp_path / "again.ome.zarr")
    with h5py.File(first / "out.ims") as a, h5py.File(tmp_path / "again.ims") as b:
        n = 0
        for ch in ("Channel 0", "Channel 1"):
            key = f"DataSet/ResolutionLevel 0/TimePoint 0/{ch}/Data"
            np.testing.assert_array_equal(a[key][:], b[key][:])
            n += a[key].size
        assert n
    folder = tmp_path / "again_spimprep"
    assert FILES <= _names(folder)  # can be reused in turn
    layout = json.loads((folder / "layout.json").read_text())
    assert layout["source_dir"] == str(moved.resolve())
    assert layout["channels"] == ["Abeta", "PI"]
    prov = json.loads((folder / "qc" / "provenance.json").read_text())
    assert prov["reused"]["folder"] == str((first / "out_spimprep").resolve())
    steps = [s["step"] for s in prov["reused"]["record"]["steps"]]
    assert "register" in steps
    assert "register" not in [s["step"] for s in prov["steps"]]


def test_reuse_keeps_the_saved_positions(first, tmp_path, make_cfg, monkeypatch):
    """The transforms belong to the saved tile positions, also if the current
    version reads other ones from the source."""
    _no_fits(monkeypatch)
    read = runfiles.read_configured_layout

    def shifted(*a, **k):
        layout = read(*a, **k)
        for t in layout.tiles:
            t.origin_um = [v + 5.0 * t.index for v in t.origin_um]
        return layout

    monkeypatch.setattr(runfiles, "read_configured_layout", shifted)
    monkeypatch.setattr(
        "spimprep_core.steps.import_tiles.read_configured_layout", shifted
    )
    out = tmp_path / "b.ome.zarr"
    cfg = make_cfg()
    pipeline.run_all(first / "raw", out, cfg, reuse=first / "out_spimprep")
    _assert_same_zarr(first / "out.ome.zarr", out)


def test_reuse_into_the_same_output(first, tmp_path, make_cfg, monkeypatch):
    """The reused folder is the one this run replaces."""
    _no_fits(monkeypatch)
    folder = tmp_path / "out_spimprep"
    shutil.copytree(first / "out_spimprep", folder)
    out = tmp_path / "out.ome.zarr"
    pipeline.run_all(first / "raw", out, make_cfg(), reuse=folder)
    _assert_same_zarr(first / "out.ome.zarr", out)
    assert FILES <= _names(folder)
    assert sorted(p.name for p in tmp_path.glob("out_spimprep*")) == ["out_spimprep"]


def test_reuse_checks(first, synthetic, tmp_path, make_cfg):
    run = pipeline.run_all
    out, cfg = tmp_path / "x.ome.zarr", make_cfg()
    bad = tmp_path / "bad"
    shutil.copytree(first / "out_spimprep", bad)
    (bad / "affines.npz").unlink()
    with pytest.raises(FileNotFoundError, match="affines.npz"):
        run(first / "raw", out, cfg, reuse=bad)
    with pytest.raises(FileNotFoundError, match="layout.json"):
        run(first / "raw", out, cfg, reuse=tmp_path / "none")
    sub = make_cfg(**{"import.subset_tiles_x": [0]})
    with pytest.raises(ValueError, match="does not have the tiles"):
        run(first / "raw", out, sub, reuse=first / "out_spimprep")
    # refused before anything is written
    assert [p.name for p in tmp_path.iterdir()] == ["bad"]


def test_saved_config_drops_machine_settings(tmp_path):
    cfg = {
        "workers": 48,
        "imaris": {"staging_dir": "/gone", "slab_z": 64},
        "import": {"channels": ["a"], "intensity_rescaling": 0.5},
    }
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(cfg))
    assert runfiles.saved_config(tmp_path) == {
        "imaris": {"slab_z": 64},
        "import": {"channels": ["a"], "intensity_rescaling": 0.5},
    }


def test_failed_run_saves_what_it_has(first, tmp_path, make_cfg, monkeypatch):
    """... under another name, leaving an earlier finished run's folder alone,
    and without files of an earlier run from the work directory."""
    done = tmp_path / "out_spimprep"
    shutil.copytree(first / "out_spimprep", done)
    before = {n: (done / n).read_bytes() for n in _names(done)}
    work = tmp_path / "work"
    work.mkdir()
    (work / "affines.npz").write_bytes(b"of an earlier run")

    def fail(*a, **k):
        raise RuntimeError("no memory")

    monkeypatch.setattr(pipeline, "register_step", fail)
    # its time stamps must be older than this run's
    import os

    os.utime(work / "affines.npz", (1, 1))
    with pytest.raises(RuntimeError, match="no memory"):
        pipeline.run_all(first / "raw", tmp_path / "out.ims", make_cfg(), work=work)
    names = _names(tmp_path / "out_spimprep_incomplete")
    want = {"config.yaml", "layout.json", "measurementInfo.txt"}
    want |= {"flatfield/channel-00/profiles.npz", "qc/provenance.json"}
    assert want <= names
    assert "affines.npz" not in names
    assert before == {n: (done / n).read_bytes() for n in _names(done)}


def test_failed_import_saves_the_settings(tmp_path, make_cfg):
    src = tmp_path / "raw"
    src.mkdir()
    (src / "measurementInfo.txt").write_text("info")
    with pytest.raises(FileNotFoundError):
        pipeline.run_all(src, tmp_path / "o.ims", make_cfg(), work=tmp_path / "w")
    names = _names(tmp_path / "o_spimprep_incomplete")
    assert {"config.yaml", "measurementInfo.txt"} <= names


def test_turned_off(tmp_path, make_cfg):
    cfg = make_cfg(save_run_files=False)
    (tmp_path / "raw").mkdir()
    with pytest.raises(FileNotFoundError):
        pipeline.run_all(tmp_path / "raw", tmp_path / "o.ims", cfg)
    assert not list(tmp_path.glob("o_spimprep*"))
