"""`spimprep run` on real lightsheet data (doi.org/10.5281/zenodo.25588129).

Needs the downloaded files; skipped unless SPIMPREP_TESTDATA is their folder:

    python spimprep_core/tests/testdata/fetch.py DATA
    SPIMPREP_TESTDATA=DATA pytest spimprep_core/tests/test_testdata.py

- spim-brain-26um: a whole brain cut into 3 x 3 tiles with known position
  errors, shading and gains. The result is checked against that truth.
- spim-crop-3um: 2 x 3 real camera tiles. There is no independent truth, so the
  result is compared with the published volume (spimprep-core 0.1.4.dev8). If a
  change is meant to alter the output, check it by eye before moving a limit.
"""

import json
import os
import zipfile
from pathlib import Path

import h5py
import numpy as np
import pytest
import zarr

from spimprep_core import cli
from spimprep_core.compare import compare_ome_zarr

pytestmark = pytest.mark.testdata

BRAIN = "spim-brain-26um"
CROP = "spim-crop-3um"


def _run(name, channels, tmp_path_factory):
    data = os.environ.get("SPIMPREP_TESTDATA")
    if not data:
        pytest.skip("SPIMPREP_TESTDATA not set")
    root = tmp_path_factory.mktemp(name)
    for f, dest in ((f"{name}_tiles.zip", root), (f"{name}.ozx", root / "ref.zarr")):
        with zipfile.ZipFile(Path(data) / f) as z:
            z.extractall(dest)
    tiles = root / f"{name}_tiles"
    out, work = root / "out.ome.zarr", root / "work"
    argv = ["run", str(tiles / "tiles"), str(out), "--work", str(work)]
    # --binning 1: the overlaps are only 40-48 pixels
    argv += ["--binning", "1", "--fusion-backend", "numpy", "--channels", *channels]
    assert not cli.main(argv)
    return tiles, work, out, root / "ref.zarr"


@pytest.fixture(scope="module")
def brain(tmp_path_factory):
    return _run(BRAIN, ["Abeta", "CD31", "YoPro"], tmp_path_factory)


@pytest.fixture(scope="module")
def crop(tmp_path_factory):
    return _run(CROP, ["Abeta", "CD31", "Iba1"], tmp_path_factory)


def _attrs(path):
    return zarr.open_group(str(path), mode="r").attrs.asdict()


def _check_metadata(tiles, out, labels):
    doc = json.loads((tiles / "dataset.json").read_text())
    attrs = _attrs(out)
    ms = attrs["multiscales"][0]
    scale = ms["datasets"][0]["coordinateTransformations"][0]["scale"][-3:]
    np.testing.assert_allclose(scale, doc["volume"]["voxel_um_zyx"], rtol=1e-4)
    assert [a["unit"] for a in ms["axes"][-3:]] == ["micrometer"] * 3
    assert attrs["xyz_orientation"] == doc["xyz_orientation"] == "RPI"
    assert [c["label"] for c in attrs["omero"]["channels"]] == labels
    assert len(ms["datasets"]) >= 2  # pyramid


def _check_qc(work):
    summary = json.loads((work / "qc/summary.json").read_text())
    assert summary["status"] == "pass", summary


def test_brain_positions(brain):
    """Registration finds the position errors that were put into the tiles."""
    tiles, work, _, _ = brain
    truth = json.loads((tiles / "truth/tiles.json").read_text())["tiles"]
    voxel = json.loads((tiles / "dataset.json").read_text())["tiles"]["voxel_um_zyx"]
    affines = np.load(work / "affines.npz")
    names = sorted(affines.files, key=lambda s: int(s.split("_")[-1]))
    assert len(names) == len(truth) == 9
    found = np.array([affines[n][:3, 3] for n in names])
    true = np.array([t["offset_um_zyx"] for t in truth])
    # tile 0 is nearly empty, and is left at its stage position on purpose
    err = ((found - true) / voxel)[1:]
    err -= np.median(err, axis=0)  # a shift common to all tiles is not an error
    assert np.abs((true / voxel)[1:]).max() == 3
    assert np.abs(err).max() < 0.5, err


def test_brain_matches_original(brain):
    """The stitched brain against the volume that the tiles were cut from."""
    tiles, work, out, ref = brain
    _check_metadata(tiles, out, ["Abeta", "CD31", "YoPro"])
    _check_qc(work)
    a = zarr.open_array(str(ref / "0"), mode="r")
    b = zarr.open_array(str(out / "0"), mode="r")
    assert a.shape == b.shape
    # up to the common shift of a few pixels, on every 4th voxel
    m, best = 20, {}
    for c in range(3):
        x = np.asarray(a[0, c], np.float32)
        y = np.asarray(b[0, c], np.float32)
        xs = x[m:-m:4, m:-m:4, m:-m:4].ravel()
        best[c] = max(
            np.corrcoef(
                xs,
                y[
                    m + dz : x.shape[0] - m + dz : 4,
                    m + dy : x.shape[1] - m + dy : 4,
                    m + dx : x.shape[2] - m + dx : 4,
                ].ravel(),
            )[0, 1]
            for dz in (-1, 0, 1)
            for dy in range(-4, 5)
            for dx in range(-4, 5)
        )
    assert min(best.values()) > 0.97, best


def test_crop_matches_published(crop):
    tiles, work, out, ref = crop
    _check_metadata(tiles, out, ["Abeta", "CD31", "Iba1"])
    _check_qc(work)
    res = compare_ome_zarr(ref, out)
    assert res["shape_a"] == res["shape_b"]
    np.testing.assert_allclose(res["origin_a"], res["origin_b"], atol=0.05)
    for ch in res["channels"]:
        assert ch["ncc"] > 0.999, res
        assert ch["mean_abs_diff_rel"] < 0.01, res


def test_crop_imaris(crop, tmp_path):
    """The .ims has the same voxels, and voxel sizes in micrometres."""
    _, _, out, _ = crop
    ims = tmp_path / "crop.ims"
    assert not cli.main(["convert", str(out), str(ims)])
    src = zarr.open_array(str(out / "0"), mode="r")
    ms = _attrs(out)["multiscales"][0]["datasets"][0]
    scale_xyz = ms["coordinateTransformations"][0]["scale"][:-4:-1]
    with h5py.File(ims) as f:
        for c in range(src.shape[1]):
            x = np.asarray(src[0, c])
            d = f[f"DataSet/ResolutionLevel 0/TimePoint 0/Channel {c}/Data"]
            nz, ny, nx = x.shape
            assert np.array_equal(d[:nz, :ny, :nx], x)
        info = f["DataSetInfo/Image"].attrs
        for i, n in enumerate((nx, ny, nz)):
            lo, hi = (float(b"".join(info[f"Ext{m}{i}"])) for m in ("Min", "Max"))
            assert (hi - lo) / n == pytest.approx(scale_xyz[i], rel=1e-3)
