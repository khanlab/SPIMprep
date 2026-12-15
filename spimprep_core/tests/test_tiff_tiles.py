"""import.mode direct: later steps read the source TIFFs in place
(WORK/raw_tiff.json) and give the same outputs as reading the raw.zarr copy."""

import json
import multiprocessing as mp

import numpy as np
import pytest
import zarr

from spimprep_core import pipeline
from spimprep_core.io.tiff_tiles import RAW_TIFF, TiffTiles, rescale_shift
from spimprep_core.steps.import_tiles import import_mode
from spimprep_core.tiles import open_raw, raw_path

from test_overlap import _assert_same


def _artefacts(work) -> dict:
    out = {}
    for name in ("affines.npz", "tilegains.npz"):
        with np.load(work / name) as z:
            out[name] = {k: z[k] for k in z.files}
    for d in sorted((work / "flatfield").glob("channel-*")):
        with np.load(d / "profiles.npz") as z:
            out[d.name] = {k: z[k] for k in z.files}
    for f in ("channelscores", "registration", "tilegains", "import"):
        j = json.loads((work / "qc" / f"{f}.json").read_text())
        for k in ("seconds", "mode"):
            j.pop(k, None)
        out[f] = j
    return out


def test_direct_run_gives_the_same_outputs(run_dirs, synthetic, make_cfg, tmp_path):
    """`run` with import.mode direct: no raw.zarr, and the tiles read, every
    intermediate, the QC and the fused image are identical to the copy run's."""
    src, _ = synthetic
    work0, out0, _ = run_dirs
    work, out = tmp_path / "work", tmp_path / "out.ome.zarr"
    pipeline.run_all(src, out, make_cfg(**{"import.mode": "direct"}), work=work)
    assert not (work / "raw.zarr").exists()
    assert raw_path(work) == work / RAW_TIFF
    assert json.loads((work / "qc" / "import.json").read_text())["mode"] == "direct"
    raw0 = zarr.open_array(str(work0 / "raw.zarr"), mode="r")
    raw1 = open_raw(raw_path(work))
    assert raw1.shape == raw0.shape and raw1.dtype == raw0.dtype
    assert raw1.chunks == raw0.chunks and raw1.shards == raw0.shards
    np.testing.assert_array_equal(raw1[:], raw0[:])
    _assert_same(_artefacts(work0), _artefacts(work))
    a = zarr.open_group(str(out0), mode="r")
    b = zarr.open_group(str(out), mode="r")
    for level in a.array_keys():
        np.testing.assert_array_equal(a[level][:], b[level][:], err_msg=level)


def test_tiff_tiles_indexing(run_dirs, synthetic, make_cfg, tmp_path):
    """TiffTiles gives raw.zarr's values for int, slice and strided keys
    (single and multi-plane runs, y windows, short keys)."""
    src, _ = synthetic
    work0 = run_dirs[0]
    work = tmp_path / "w"
    pipeline.run_import(src, work, make_cfg(**{"import.mode": "direct"}))
    raw0 = zarr.open_array(str(work0 / "raw.zarr"), mode="r")
    a = TiffTiles(work / RAW_TIFF)
    n_t, n_c, n_z, n_y, n_x = a.shape
    keys = [
        0,
        (1, 0),
        (2, 1, 5),
        (slice(0, 2), slice(None), slice(3, 40)),
        (0, slice(None), slice(None, None, 7), slice(None, None, 8), slice(1, None, 3)),
        (3, 1, slice(10, 30), slice(5, 9)),  # sparse rows: one read per plane
        (3, 1, slice(10, 30, 4), slice(0, n_y)),
        (slice(None), 0, n_z - 1, slice(n_y - 3, None), -1),
        (-1, -1, -1),
        (1, slice(None), slice(4, 4)),  # empty
        (Ellipsis, slice(2, 5)),
    ]
    for k in keys:
        np.testing.assert_array_equal(a[k], raw0[k], err_msg=str(k))


@pytest.mark.parametrize(
    "start_method",
    [
        pytest.param(
            "fork",
            marks=pytest.mark.skipif(
                "fork" not in mp.get_all_start_methods(), reason="no fork (Windows)"
            ),
        ),
        "spawn",
    ],
)
def test_direct_steps_under_start_method(
    run_dirs, synthetic, make_cfg, tmp_path, start_method
):
    """Flatfield fit, scoring, background check, registration and gains from
    the TIFFs in pool workers (fork, and spawn as on macOS / Windows), and
    flatfield.write_corrected: the same as from raw.zarr."""
    src, _ = synthetic
    opts = {
        "registration.exclude_background_min_tiles": 1,
        "start_method": start_method,
        "import.intensity_rescaling": 0.5,  # the default for real data
    }
    for mode in ("copy", "direct"):
        w, c = tmp_path / mode, make_cfg(**opts, **{"import.mode": mode})
        pipeline.run_import(src, w, c)
        pipeline.run_flatfield(w, c)
        pipeline.run_register(w, c)
    _assert_same(_artefacts(tmp_path / "copy"), _artefacts(tmp_path / "direct"))
    raw0 = zarr.open_array(str(tmp_path / "copy" / "raw.zarr"), mode="r")[:]
    np.testing.assert_array_equal(open_raw(raw_path(tmp_path / "direct"))[:], raw0)
    for mode in ("copy", "direct"):
        c = make_cfg(**opts, **{"import.mode": mode, "flatfield.write_corrected": True})
        pipeline.run_flatfield(tmp_path / mode, c, fit=False)
    a = zarr.open_array(str(tmp_path / "copy" / "flatcorr.zarr"), mode="r")[:]
    b = zarr.open_array(str(tmp_path / "direct" / "flatcorr.zarr"), mode="r")[:]
    np.testing.assert_array_equal(a, b)


def test_direct_source_changed(synthetic, make_cfg, tmp_path):
    """A source TIFF changed after a direct import: later steps refuse to run;
    a copy import afterwards replaces raw_tiff.json (and the reverse)."""
    import os

    import shutil

    from spimprep_core.steps import flatfield

    src0, _ = synthetic
    src = tmp_path / "src"
    shutil.copytree(src0, src)
    work = tmp_path / "w"
    cfg = make_cfg(**{"import.mode": "direct"})
    pipeline.run_import(src, work, cfg)
    pipeline.run_flatfield(work, cfg)
    f = sorted(src.rglob("*.tif"))[0]
    st = f.stat()
    os.utime(f, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    flatfield._CHECKED.clear()
    with pytest.raises(RuntimeError, match="changed since the import"):
        pipeline.run_register(work, cfg)
    pipeline.run_import(src, work, make_cfg(**{"import.mode": "copy"}))
    assert not (work / RAW_TIFF).exists() and raw_path(work).name == "raw.zarr"
    pipeline.run_import(src, work, cfg)
    assert not (work / "raw.zarr").exists() and raw_path(work).name == RAW_TIFF


def test_import_mode_auto(monkeypatch, make_cfg):
    from spimprep_core.steps import overlap

    cfg = make_cfg(**{"import.mode": "auto"})
    for net, mode in ((True, "copy"), (False, "direct"), (None, "copy")):
        monkeypatch.setattr(overlap, "is_network_path", lambda p, net=net: net)
        assert import_mode(cfg, "/x") == mode
    assert import_mode(make_cfg(), "/x") == "copy"  # tests pin copy
    with pytest.raises(ValueError):
        import_mode(make_cfg(**{"import.mode": "nope"}))


@pytest.mark.parametrize("rescale", [1.0, 0.5, 0.25, 0.3, 2.0])
def test_rescale_like_import(rescale):
    """TiffTiles' rescaling (a shift for powers of two) gives the import's
    values for every uint16."""
    x = np.arange(2**16, dtype=np.uint16)
    a = TiffTiles.__new__(TiffTiles)
    a.rescale = rescale
    a._shift = rescale_shift(rescale)
    want = x if rescale == 1.0 else (x * np.float32(rescale)).astype(np.uint16)
    np.testing.assert_array_equal(a._convert(x), want)
