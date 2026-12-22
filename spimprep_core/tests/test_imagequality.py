"""Image-quality QC: measurements recover known defects in synthetic tiles."""

import json
import shutil

import numpy as np
import pytest

from spimprep_core import pipeline, qc
from spimprep_core.qc import imagequality as iq
from spimprep_core.testing import write_blaze_dataset
from spimprep_core.tiles import correct


def _load(work, name="imagequality"):
    return json.loads((work / "qc" / f"{name}.json").read_text())


@pytest.fixture(scope="module")
def saturated_blaze(tmp_path_factory):
    """Two tiles, two channels: 300 saturated voxels in tile 1 of channel 0;
    channel 1 piles up at 4095 (a 12-bit camera)."""
    rng = np.random.default_rng(0)
    tiles, stage = {}, {}
    for k in range(2):
        x = rng.integers(100, 3000, (2, 40, 64, 48)).astype(np.uint16)
        tiles[("00", f"{k:02d}")] = x
        stage[("00", f"{k:02d}")] = (k * 40.0, 0.0)
    tiles[("00", "01")][0].reshape(-1)[:300] = 65535
    tiles[("00", "00")][1].reshape(-1)[50:150] = 4095
    out = tmp_path_factory.mktemp("sat") / "blaze"
    write_blaze_dataset(out, tiles, stage, (2.0, 1.0, 1.0))
    return out


@pytest.mark.parametrize("mode", ["copy", "direct"])
@pytest.mark.parametrize("rescale", [1.0, 0.5])
def test_saturated_fraction(saturated_blaze, make_cfg, tmp_path, mode, rescale):
    cfg = make_cfg(
        **{
            "import.mode": mode,
            "import.intensity_rescaling": rescale,
            "import.z_slab": 7,  # several reads per task
            "import.shard_zyx": [16, 64, 48],
        }
    )
    pipeline.run_import(saturated_blaze, tmp_path, cfg)
    n = 40 * 64 * 48
    imp = _load(tmp_path, "import")
    assert imp["saturation_value"] == 65535
    got = [t["saturated_fraction"] for t in imp["tiles"]]
    np.testing.assert_allclose(got, [[0, 0], [300 / n, 0]], rtol=1e-3)
    assert imp["tiles"][1]["source_max"][0] == 65535  # before the rescaling
    assert imp["tiles"][1]["source_max_voxels"][0] == 300

    iq.run(tmp_path, cfg)
    ch = _load(tmp_path)["channels"]
    s = ch["Abeta"]["saturation"]
    assert s["saturated_fraction"] == pytest.approx(150 / n, rel=1e-3)
    assert (s["worst_tile"], s["n_tiles_saturated"]) == (1, 1)
    # nothing at 65535, but a pile-up at the camera's real maximum
    s = ch["PI"]["saturation"]
    assert s["saturated_fraction"] == 0 and s["worst_tile"] is None
    assert (s["source_max"], s["source_max_voxels"]) == (4095, 100)
    # no corrections yet: nothing clipped, and saturated voxels don't count
    assert ch["Abeta"]["clipping"]["clipped_fraction"] == 0


def test_saturation_value(saturated_blaze, make_cfg, tmp_path):
    cfg = make_cfg(**{"import.saturation_value": 4095})
    pipeline.run_import(saturated_blaze, tmp_path, cfg)
    n = 40 * 64 * 48
    got = [t["saturated_fraction"] for t in _load(tmp_path, "import")["tiles"]]
    np.testing.assert_allclose(got, [[0, 100 / n], [300 / n, 0]], rtol=1e-3)


def test_count_clipped():
    """Counts the voxels that the corrections clip and the camera did not."""
    x = np.array([[1000, 40000, 60000, 65535]], np.uint16)
    flat = np.array([[1.0, 0.5, 0.95, 0.9]], np.float32)
    assert iq.count_clipped(x) == 0
    assert iq.count_clipped(x, flat) == 1  # 40000 / 0.5
    gain = np.float32(1.1)
    assert iq.count_clipped(x, flat, factors=gain) == 2  # 60000 / 0.95 * 1.1
    out = correct(x, flat, factors=gain)
    assert int(((out == 65535) & (x < 65535)).sum()) == 2


def test_sample_planes():
    p = iq.sample_planes(3, 40, 4)
    assert len(p) == 12 and p == iq.sample_planes(3, 40, 4)
    for t in range(3):
        assert [z // 10 for tt, z in p if tt == t] == [0, 1, 2, 3]
    assert len(iq.sample_planes(2, 3, 8)) == 6  # fewer planes than asked for


def test_run_measures_and_reports(run_dirs, tmp_path):
    work, out, _ = run_dirs
    res = _load(work)
    assert set(res["channels"]) == {"Abeta", "PI"}
    for v in res["channels"].values():
        assert v["saturation"]["saturated_fraction"] is not None
        assert v["clipping"]["n_planes"] == 6 * 8
    html = out.with_name("out_qc.html").read_text()
    assert ">Image quality</h2>" in html and "clipped by corrections" in html
    # never a check
    ids = {c["id"] for c in _load(work, "summary")["checks"]}
    assert not [i for i in ids if "satur" in i or "clip" in i or "quality" in i]


def test_kept_without_the_raw_tiles(run_dirs, make_cfg, tmp_path, monkeypatch):
    work = tmp_path / "work"
    shutil.copytree(run_dirs[0], work)
    cfg = make_cfg()
    before = _load(work)

    def fail(*a, **k):
        raise AssertionError("measured again")

    with monkeypatch.context() as m:
        m.setattr(iq, "measure_sampled", fail)
        assert iq.run(work, cfg) == before  # nothing changed: reused
        cfg2 = make_cfg(**{"qc.image_quality.planes_per_tile": 2})
        with pytest.raises(AssertionError):
            iq.run(work, cfg2)
        # a failed measurement does not lose the checks
        assert qc.run(work, report=False, cfg=cfg2)["checks"]
        shutil.rmtree(work / "raw.zarr")
        assert iq.run(work, cfg2)["channels"] == before["channels"]
    # disabled: the earlier file is not touched
    off = make_cfg(**{"qc.image_quality.enabled": False})
    assert iq.run(work, off) is None
    # nothing measured before and no tiles: saturation only
    (work / "qc" / "imagequality.json").unlink()
    ch = iq.run(work, cfg)["channels"]["PI"]
    assert ch["saturation"] and "clipping" not in ch
