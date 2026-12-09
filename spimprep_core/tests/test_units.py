"""Fast unit tests: config, Blaze parsing and reading, gain solver."""

import os

import numpy as np
import pytest

from spimprep_core import cli
from spimprep_core import config as config_mod
from spimprep_core import normalize
from spimprep_core.io import blaze_tif
from spimprep_core.io.blaze import read_blaze_layout
from spimprep_core.layout import TileLayout
from spimprep_core.testing import write_stack


def test_config_precedence(tmp_path):
    f = tmp_path / "c.yaml"
    f.write_text("fusion:\n  backend: numpy\n  n_workers: 3\nworkers: 5\n")
    config_mod.save({"workers": 2, "flatfield": {"enabled": False}}, tmp_path / "w")
    cfg = config_mod.load(
        work=tmp_path / "w", config_files=[f], overrides={"fusion.n_workers": 7}
    )
    assert cfg["workers"] == 5  # file beats work config
    assert cfg["flatfield"]["enabled"] is False  # from work config
    assert cfg["fusion"]["backend"] == "numpy"
    assert cfg["fusion"]["n_workers"] == 7  # flag beats file
    assert cfg["fusion"]["dispatch"] == "initializer"  # default kept


def test_cli_flags_map_to_config():
    args = cli.build_parser().parse_args(
        [
            "run",
            "in",
            "out.ome.zarr",
            "--channels",
            "A",
            "B",
            "--binning",
            "2",
            "--no-gains",
            "--reg-channel",
            "1",
            "--set",
            "fusion.dispatch=per_task",
        ]
    )
    cfg = cli.resolve_config(args)
    assert cfg["import"]["channels"] == ["A", "B"]
    assert cfg["registration"]["registration_binning"] == {"z": 2, "y": 2, "x": 2}
    assert cfg["intensity_normalization"]["enabled"] is False
    assert cfg["registration_channel"] == 1
    assert cfg["fusion"]["dispatch"] == "per_task"


def test_blaze_layout(synthetic):
    src, truth = synthetic
    layout = read_blaze_layout(src, channels=["Abeta", "PI"])
    assert layout.n_tiles == 6 and layout.channels == ["Abeta", "PI"]
    assert layout.shape_zyx == list(truth["volume"].shape[1:2]) + [192, 160]
    np.testing.assert_allclose(layout.origins(), truth["stage_origins"], atol=1e-4)
    # tiles are numbered over product(tiles_x, tiles_y)
    assert [t.grid for t in layout.tiles][:3] == [
        ["00", "00"],
        ["00", "01"],
        ["00", "02"],
    ]
    sub = read_blaze_layout(src, subset_tiles_x=[1], subset_tiles_y=[0, 2])
    assert [t.grid for t in sub.tiles] == [["01", "00"], ["01", "02"]]
    with pytest.raises(ValueError):
        read_blaze_layout(src, channels=["only-one"])
    # layout json round trip
    layout.save(src.parent / "layout.json")
    assert TileLayout.load(src.parent / "layout.json") == layout


def test_blaze_tif_fast_and_portable_read(tmp_path, monkeypatch):
    rng = np.random.default_rng(1)
    data = rng.integers(0, 4000, (12, 37, 21), dtype=np.uint16)
    p = tmp_path / "x.ome.tif"
    write_stack(p, data, '<OME><Image><Pixels SizeZ="12"/></Image></OME>')
    r = blaze_tif.BlazeTiff(str(p))
    assert r.fast and r.shape == data.shape
    np.testing.assert_array_equal(r.read(2, 9), data[2:9])
    # Windows has no os.preadv: seek + readinto path
    monkeypatch.delattr(os, "preadv", raising=False)
    np.testing.assert_array_equal(r.read(5, 12), data[5:12])
    np.testing.assert_array_equal(r[3], data[3])


def test_solve_gains_recovers_known_gains():
    # 4 x 4 tile grid, face neighbours
    n = 16
    pairs = [(i, i + 1) for i in range(n) if i % 4 != 3] + [
        (i, i + 4) for i in range(12)
    ]
    rng = np.random.default_rng(0)
    g_true = rng.normal(0, 0.1, n)
    g_true -= g_true.mean()
    r = np.array([g_true[i] - g_true[j] for i, j in pairs])
    g, res = normalize.solve_gains(n, pairs, r)
    np.testing.assert_allclose(g, g_true, atol=1e-8)
    # one bad overlap measurement: the robust solve down-weights it
    r[5] += 0.5
    g, _, w = normalize.solve_gains_robust(n, pairs, r)
    assert np.abs(g - g_true).max() < 0.05
    assert w[5] < 0.5 * np.median(w)
