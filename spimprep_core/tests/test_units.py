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


def _write_ome(path, data, origin, chunks=(1, 1, 4, 16, 16)):
    import zarr

    g = zarr.open_group(str(path), mode="w", zarr_format=2)
    g.create_array("0", data=data, chunks=chunks)
    g.attrs["multiscales"] = [
        {
            "datasets": [
                {
                    "path": "0",
                    "coordinateTransformations": [
                        {"type": "scale", "scale": [1, 1, 4.0, 1.5, 1.5]},
                        {"type": "translation", "translation": [0, 0, *origin]},
                    ],
                }
            ]
        }
    ]


def test_compare_streaming_matches_numpy(tmp_path):
    from spimprep_core.compare import compare_ome_zarr

    rng = np.random.default_rng(0)
    a = rng.integers(0, 3000, (1, 2, 21, 40, 33), dtype=np.uint16)
    b = a.copy()
    b[..., ::3, :, :] += rng.integers(0, 50, b[..., ::3, :, :].shape, dtype=np.uint16)
    # b starts 2 planes / 3 rows later: compare a[2:, 3:] with b[:-2, :-3]
    _write_ome(tmp_path / "a.zarr", a, (0.0, 0.0, 0.0))
    _write_ome(tmp_path / "b.zarr", b[:, :, :-2, :-3], (8.0, 4.5, 0.0))
    a_c = a[0, :, 2:, 3:].astype(np.float64)
    b_c = b[0, :, :-2, :-3].astype(np.float64)
    # 0: one plane and one row per block; 512: everything in one block
    for slab_mb in (0, 512):
        res = compare_ome_zarr(
            tmp_path / "a.zarr", tmp_path / "b.zarr", slab_mb=slab_mb
        )
        assert res["voxel_offset_b_in_a"] == [2, 3, 0]
        assert res["common_shape"] == [2, 19, 37, 33]
        for c, ch in enumerate(res["channels"]):
            x, y = a_c[c].ravel(), b_c[c].ravel()
            d = np.abs(x - y)
            rng_ = np.percentile(np.concatenate([x, y]), 99.9, method="lower") - min(
                x.min(), y.min()
            )
            assert ch["ncc"] == pytest.approx(np.corrcoef(x, y)[0, 1], abs=1e-9)
            assert ch["mean_abs_diff_rel"] == pytest.approx(d.mean() / rng_)
            assert ch["p99_abs_diff_rel"] == pytest.approx(
                np.percentile(d, 99, method="lower") / rng_
            )
            assert ch["frac_identical"] == pytest.approx((d == 0).mean())


def _worker_env():
    import numpy  # noqa: F401  (imported after the limits are set)

    return os.environ.get("OPENBLAS_NUM_THREADS"), _INIT_SEEN


_INIT_SEEN = None


def _record_init(value):
    global _INIT_SEEN
    _INIT_SEEN = value


def test_spawn_pool_limits_threads_and_runs_initializer(monkeypatch):
    from spimprep_core import parallel

    monkeypatch.delenv("OPENBLAS_NUM_THREADS", raising=False)
    with parallel.pool(
        2, initializer=_record_init, initargs=(42,), start_method="spawn"
    ) as ex:
        res = [ex.submit(_worker_env).result() for _ in range(2)]
    assert res == [("1", 42)] * 2
    # a single-worker pool is not limited (e.g. the BaSiC fit on CPU)
    with parallel.pool(1, start_method="spawn") as ex:
        assert ex.submit(_worker_env).result()[0] is None


@pytest.mark.parametrize("factors", [(2, 2, 2), (1, 2, 2), (2, 1, 2)])
def test_level1_downsample_matches_multiview_stitcher(factors):
    """The worker-side level-1 downsample equals multiview-stitcher's pyramid
    (dask coarsen of mean cast to the dtype, trim_excess), block by block,
    including odd array sizes."""
    import dask.array as da
    from multiview_stitcher.ngff_utils import mean_dtype

    from spimprep_core.stitching._fusion_pool import downsample

    rng = np.random.default_rng(1)
    full = rng.integers(0, 65535, (1, 2, 37, 45, 29)).astype(np.uint16)
    ref = da.coarsen(
        mean_dtype,
        da.from_array(full),
        axes={0: 1, 1: 1, 2: factors[0], 3: factors[1], 4: factors[2]},
        trim_excess=True,
    ).compute()
    chunk = 16
    out = np.zeros_like(ref)
    for z in range(0, 37, chunk):
        for y in range(0, 45, chunk):
            for x in range(0, 29, chunk):
                region = (slice(0, 1), slice(0, 2)) + tuple(
                    slice(a, min(a + chunk, n)) for a, n in zip((z, y, x), (37, 45, 29))
                )
                ds = downsample(full[region], region, full.shape, factors)
                dst = (slice(0, 1), slice(0, 2)) + tuple(
                    slice(r.start // f, r.start // f + s)
                    for r, f, s in zip(region[2:], factors, ds.shape[2:])
                )
                out[dst] = ds
    np.testing.assert_array_equal(out, ref)


def test_provenance_helpers(tmp_path, monkeypatch):
    from spimprep_core import provenance

    (tmp_path / "a.tif").write_bytes(b"x" * 10)
    (tmp_path / "b.tif").write_bytes(b"y" * 5)
    inp = provenance.input_listing(tmp_path, ["a.tif", "b.tif", "missing.tif"])
    assert inp["n_files"] == 3
    assert inp["total_bytes"] == 15
    assert inp["files"][2] == {"name": "missing.tif", "size": None}

    host = provenance.host_info()
    assert host["cpus_available"] >= 1 and host["python"]
    assert provenance.version_string().startswith(provenance.__version__)

    work = tmp_path / "work"
    with provenance.step(work, "a", {"k": 1}):
        pass
    doc = provenance.record_step(work, "b", None, provenance.now(), 1.25, x=2)
    assert [s["step"] for s in doc["steps"]] == ["a", "b"]
    assert doc["config"] == {"k": 1}  # kept when a step passes no config
    assert doc["steps"][1]["x"] == 2 and doc["steps"][1]["seconds"] == 1.2
    summ = provenance.summary(provenance.output_record(doc))
    assert summ["Steps"].startswith("a 0s, b 1s")
    assert all(isinstance(v, str) for v in summ.values())

    # a failed step is not recorded
    with pytest.raises(RuntimeError):
        with provenance.step(work, "c", None):
            raise RuntimeError
    assert len(provenance.load(work)["steps"]) == 2


def test_version_single_source():
    import importlib.metadata

    import spimprep_core

    assert importlib.metadata.version("spimprep-core") == spimprep_core.__version__
