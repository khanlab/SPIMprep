"""Imaris (.ims) writer: structure, attributes, pyramid and round-trip of values,
checked against an independent re-implementation of the ImarisConvert rules."""

import h5py
import numpy as np
import pytest
import zarr

from spimprep_core import cli, pipeline
from spimprep_core.io import imaris

CHUNKS = (32, 128, 128)


def write_ome_zarr(path, data, voxel_zyx, names=None):
    """Minimal NGFF 0.4 OME-Zarr (c, z, y, x), one level."""
    g = zarr.open_group(str(path), mode="w", zarr_format=2)
    g.create_array("0", data=data, chunks=(1, 64, 128, 128))
    axes = [{"name": "c", "type": "channel"}] + [
        {"name": a, "type": "space", "unit": "micrometer"} for a in "zyx"
    ]
    attrs = {
        "multiscales": [
            {
                "version": "0.4",
                "axes": axes,
                "datasets": [
                    {
                        "path": "0",
                        "coordinateTransformations": [
                            {"type": "scale", "scale": [1.0, *voxel_zyx]}
                        ],
                    }
                ],
            }
        ]
    }
    if names:
        attrs["omero"] = {"channels": [{"label": n} for n in names]}
    g.attrs.update(attrs)
    return path


def reference_pyramid(vol, voxel):
    """Levels by the documented rules, written independently of the writer:
    halve dims whose voxel size is < 2x the smallest, floor sizes, truncated
    mean, stop once a level fits in one chunk."""
    levels = [vol]
    vs = np.array(voxel, float)
    while levels[-1].size > np.prod(CHUNKS):
        cur = levels[-1]
        h = [
            n > 1 and v < 2 * vs[np.array(cur.shape) > 1].min()
            for v, n in zip(vs, cur.shape)
        ]
        if not any(h):
            break
        a = cur.astype(np.uint64)
        for ax, hd in enumerate(h):
            if hd:
                n = a.shape[ax] // 2 * 2
                a = np.take(a, np.arange(0, n, 2), ax) + np.take(
                    a, np.arange(1, n, 2), ax
                )
        a //= 2 ** sum(h)
        levels.append(a.astype(np.uint16))
        vs = np.where(h, vs * 2, vs)
    return levels


def read_attr(obj, key):
    return obj.attrs[key].tobytes().decode()


@pytest.fixture(scope="module")
def volumes():
    rng = np.random.default_rng(0)
    out = {}
    # anisotropic (z never halved here) and isotropic (z halved, odd sizes);
    # z spans two slabs of 64 planes
    for name, shape, voxel in (
        ("aniso", (2, 77, 300, 263), (4.0, 1.0, 1.0)),
        ("iso", (2, 75, 301, 281), (2.0, 2.0, 2.0)),
    ):
        data = rng.integers(0, 4000, size=shape, dtype=np.uint16)
        data[1] //= 3
        data[:, :, :5] = 0
        out[name] = (data, voxel)
    return out


@pytest.mark.parametrize("start_method", ["fork", "spawn"])
@pytest.mark.parametrize("case", ["aniso", "iso"])
def test_ims_structure_and_values(tmp_path, volumes, case, start_method):
    import multiprocessing as mp

    if start_method not in mp.get_all_start_methods():
        pytest.skip(f"{start_method} not available")
    data, voxel = volumes[case]
    src = write_ome_zarr(tmp_path / "in.ome.zarr", data, voxel, ["Abeta", "PI"])
    out = tmp_path / "out.ims"
    imaris.zarr_to_ims(
        src,
        out,
        channel_colors=["00FF00", (1.0, 1.0, 1.0)],
        n_workers=2,
        n_threads=2,
        slab_z=64,
        start_method=start_method,
        staging_dir=tmp_path / "staging",
        image_name="sample",
    )
    assert out.exists() and not list((tmp_path / "staging").iterdir())

    with h5py.File(out, "r") as f:
        assert read_attr(f, "ImarisVersion") == "5.5.0"
        assert read_attr(f, "DataSetDirectoryName") == "DataSet"
        info = f["DataSetInfo"]
        img = info["Image"]
        assert read_attr(img, "Name") == "sample"
        assert int(read_attr(img, "X")) == data.shape[3]
        assert int(read_attr(img, "Z")) == data.shape[1]
        assert float(read_attr(img, "ExtMax2")) == pytest.approx(
            data.shape[1] * voxel[0]
        )
        assert read_attr(info["Channel 0"], "Name") == "Abeta"
        assert read_attr(info["Channel 1"], "Name") == "PI"
        assert read_attr(info["Channel 0"], "Color") == "0.000 1.000 0.000"
        th = f["Thumbnail/Data"]
        assert th.dtype == np.uint8 and th.shape[1] % 4 == 0
        assert max(th.shape[0], th.shape[1] // 4) == 256

        for c in range(data.shape[0]):
            ref = reference_pyramid(data[c], voxel)
            n_levels = len([k for k in f["DataSet"] if k.startswith("ResolutionLevel")])
            assert n_levels == len(ref) >= 3
            for r, lvl in enumerate(ref):
                g = f[f"DataSet/ResolutionLevel {r}/TimePoint 0/Channel {c}"]
                d = g["Data"]
                assert d.chunks == CHUNKS
                assert d.compression == "gzip" and d.compression_opts == 2
                assert not d.shuffle
                assert d.shape == tuple(
                    -(-n // k) * k for n, k in zip(lvl.shape, CHUNKS)
                )
                assert [int(read_attr(g, f"ImageSize{a}")) for a in "ZYX"] == list(
                    lvl.shape
                )
                arr = d[...]
                z, y, x = lvl.shape
                np.testing.assert_array_equal(arr[:z, :y, :x], lvl)
                assert (
                    not arr[z:].any()
                    and not arr[:, y:].any()
                    and not arr[:, :, x:].any()
                )
                h = g["Histogram"][...]
                h1024 = g["Histogram1024"][...]
                assert h.shape == (256,) and h1024.shape == (1024,)
                assert h.sum() == h1024.sum() == lvl.size
                vmax = int(lvl.max())
                assert float(read_attr(g, "HistogramMax")) == vmax
                ref_h = np.bincount(
                    lvl.ravel().astype(np.int64) * 256 // (vmax + 1), minlength=256
                )
                np.testing.assert_array_equal(h, ref_h)


def test_convert_cli_defaults(tmp_path, volumes):
    data, voxel = volumes["iso"]
    src = write_ome_zarr(tmp_path / "in.ome.zarr", data, voxel, ["A", "B"])
    out = tmp_path / "x.ims"
    assert cli.main(["convert", str(src), str(out), "--ims-workers", "2"]) == 0
    with h5py.File(out, "r") as f:
        info = f["DataSetInfo"]
        assert read_attr(info["Channel 1"], "Name") == "B"
        assert read_attr(info["Channel 1"], "Color") == "0.000 1.000 0.000"
        assert read_attr(info["Image"], "Name") == "x"
        np.testing.assert_array_equal(
            f["DataSet/ResolutionLevel 0/TimePoint 0/Channel 0/Data"][
                : data.shape[1], : data.shape[2], : data.shape[3]
            ],
            data[0],
        )


def test_output_paths(tmp_path):
    op = pipeline.output_paths
    assert op("a/s.ome.zarr") == {"ome_zarr": pipeline.Path("a/s.ome.zarr")}
    assert op("a/s.IMS") == {"imaris": pipeline.Path("a/s.IMS")}
    assert op("a/s") == {"ome_zarr": pipeline.Path("a/s.ome.zarr")}
    both = op("a/s.ims", ["imaris", "ome_zarr"])
    assert both == {
        "ome_zarr": pipeline.Path("a/s.ome.zarr"),
        "imaris": pipeline.Path("a/s.ims"),
    }
    assert op("a/s.zarr", ["imaris"]) == {"imaris": pipeline.Path("a/s.ims")}
    with pytest.raises(ValueError):
        op("a/s", ["tiff"])
    assert pipeline.default_work_dir("a/s.ims") == pipeline.Path("a/s_work")


def test_imaris_channel_colors(make_cfg):
    cfg = make_cfg()
    assert pipeline.imaris_channel_colors(["Abeta", "PI"], cfg) == ["00FF00", "FFFFFF"]
    # one channel without a mapping: Imaris default colours for all
    assert pipeline.imaris_channel_colors(["Abeta", "Lectin"], cfg) is None


def test_pyramid_shapes_large_volume(monkeypatch):
    """> 2**31 voxels: np.prod counts in int32 on Windows with numpy < 2 and
    wrapped negative, so only level 0 was written (Imaris hung on open).
    Emulate that np.prod here so the check also bites on Linux."""
    real_prod = np.prod

    def prod_int32(a, *args, **kw):
        return real_prod(a, *args, **{"dtype": np.int32, **kw})

    monkeypatch.setattr(np, "prod", prod_int32)
    shape = (2463, 2560, 1142)
    shapes, halved = imaris.pyramid_shapes(shape, (2.757, 1.625, 1.625))
    assert shapes == [
        (2463, 2560, 1142),
        (1231, 1280, 571),
        (615, 640, 285),
        (307, 320, 142),
        (153, 160, 71),
        (76, 80, 35),
    ]
    assert halved[1:] == [(True, True, True)] * 5
