"""The experimental even_blur step, with a stand-in for the evenblur package."""

import json
import shutil
import sys
import types
from dataclasses import dataclass, field

import numpy as np
import pytest
import zarr

from spimprep_core import config as config_mod
from spimprep_core import pipeline
from spimprep_core.steps import even_blur


@dataclass
class Plan:
    ok: bool
    weights: np.ndarray
    reason: str = "because"
    target: float = 20.0
    strength: float = 0.5
    sharpen: float = 1.0

    def record(self):
        return {"ok": self.ok}


@dataclass
class Fake:
    ok: tuple = (True, False)
    calls: list = field(default_factory=list)

    def plan_mosaic(self, opener, rows, cols, spacing, step, workers, opts, context):
        shape = opener().shape
        self.calls.append((rows.tolist(), cols.tolist(), step))
        w = np.ones((cols.max() + 1, shape[4]), np.float32)
        return [Plan(ok, w) for ok in self.ok]


@pytest.fixture
def fake(monkeypatch):
    f = Fake()
    m = types.ModuleType("evenblur.mosaic")
    m.plan_mosaic = f.plan_mosaic
    m.MosaicOptions = dict
    m.correct_strip = lambda raw, plan, col, seed: (np.asarray(raw) // 2)
    pkg = types.ModuleType("evenblur")
    pkg.mosaic = m
    monkeypatch.setitem(sys.modules, "evenblur", pkg)
    monkeypatch.setitem(sys.modules, "evenblur.mosaic", m)
    return f


def fused(path):
    return zarr.open_group(str(path), mode="r")["0"][0]  # c, z, y, x


def copy_work(run_dirs, tmp_path):
    shutil.copytree(run_dirs[0], tmp_path / "work")
    return tmp_path / "work"


def test_off_by_default():
    assert config_mod.load()["even_blur"]["enabled"] is False


def test_off_ignores_earlier_results(run_dirs, make_cfg, tmp_path, fake):
    work, cfg = copy_work(run_dirs, tmp_path), make_cfg()
    on = make_cfg(**{"even_blur.enabled": True})
    pipeline.run_even_blur(work, on)
    pipeline.run_fuse(work, tmp_path / "off.ome.zarr", cfg)
    assert np.array_equal(fused(tmp_path / "off.ome.zarr"), fused(run_dirs[1]))


def test_fusion_reads_the_corrected_tiles(run_dirs, make_cfg, tmp_path, fake):
    work = copy_work(run_dirs, tmp_path)
    cfg = make_cfg(**{"even_blur.enabled": True})
    with pytest.raises(RuntimeError, match="even-blur"):
        pipeline.run_fuse(work, tmp_path / "early.ome.zarr", cfg)
    pipeline.run_even_blur(work, cfg)
    # 2 x 3 tiles; columns count along +x, rows along +y
    assert fake.calls == [([0, 0, 0, 1, 1, 1], [0, 1, 2, 0, 1, 2], 128)]
    a = zarr.open_array(str(work / "raw.zarr"), mode="r")[:]
    b = zarr.open_array(str(work / even_blur.EVEN_ZARR), mode="r")[:]
    assert np.array_equal(b[:, 0], a[:, 0] // 2) and np.array_equal(b[:, 1], a[:, 1])
    pipeline.run_fuse(work, tmp_path / "on.ome.zarr", cfg)
    x, y = fused(run_dirs[1]).astype(float), fused(tmp_path / "on.ome.zarr")
    ok = x[0] < 30000  # the brightest voxels clip in x, not in y
    # the correction reached the output (halving rounds, then the flatfield scales that)
    assert ok.mean() > 0.9 and np.abs(y[0] - x[0] / 2)[ok].max() <= 4
    assert np.array_equal(x[1], y[1])  # not calibrated: unchanged
    rec = json.loads((work / even_blur.EVEN_JSON).read_text())
    assert [c["ok"] for c in rec["channels"]] == [True, False]


def test_nothing_to_correct(run_dirs, make_cfg, tmp_path, fake):
    work = copy_work(run_dirs, tmp_path)
    cfg = make_cfg(**{"even_blur.enabled": True})
    fake.ok = (False, False)
    pipeline.run_even_blur(work, cfg)
    assert not (work / even_blur.EVEN_ZARR).exists()
    pipeline.run_fuse(work, tmp_path / "on.ome.zarr", cfg)
    assert np.array_equal(fused(tmp_path / "on.ome.zarr"), fused(run_dirs[1]))


def test_checked_before_the_run(make_cfg, tmp_path, monkeypatch, fake):
    def run(**kw):
        cfg = make_cfg(**{"even_blur.enabled": True}, **kw)
        pipeline.run_all(tmp_path / "none", tmp_path / "x.ome.zarr", cfg)

    with pytest.raises(ValueError, match="write_corrected"):
        run(**{"flatfield.write_corrected": True})
    with pytest.raises(ValueError, match="translation"):
        run(**{"fusion.method": "multiview-stitcher"})
    with pytest.raises(ValueError, match="subset_tiles_x"):
        run(**{"import.subset_tiles_x": [1, 2]})
    monkeypatch.setitem(sys.modules, "evenblur", None)
    monkeypatch.delitem(sys.modules, "evenblur.mosaic")
    with pytest.raises(RuntimeError, match="evenblur package"):
        run()
