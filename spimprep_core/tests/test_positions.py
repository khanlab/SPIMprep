"""Tile positions: from measurementInfo.txt, never from the OME metadata unless
that is asked for (issue #137)."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest
import zarr

from spimprep_core import cli, pipeline
from spimprep_core.io import measurement_info as mi
from spimprep_core.io.blaze import read_blaze_layout
from spimprep_core.layout import TileLayout
from spimprep_core.steps.register import load_affines
from spimprep_core.testing import make_synthetic_blaze, measurement_info_text

SHAPE, SPACING = (40, 192, 160), (2.0, 1.0, 1.0)


@pytest.fixture(scope="module")
def narrow(tmp_path_factory):
    """2 x 3 tiles that overlap by 8 px in x (40 in y); the OME metadata claims
    80 px in x."""
    src = tmp_path_factory.mktemp("narrow") / "blaze"
    truth = make_synthetic_blaze(
        src, overlap_px=(40, 8), ome_overlap_px=(40, 80), jitter_um=0
    )
    return src, truth


def _summary(work):
    s = json.loads((Path(work) / "qc" / "summary.json").read_text())
    return s, {c["id"]: c for c in s["checks"]}


# ---- the file ---------------------------------------------------------------------


@pytest.mark.parametrize("overlap_first", [False, True])
def test_parse_both_layouts(overlap_first):
    text = measurement_info_text(
        (-16802.26, -3138.02, 32),
        (-31089.86, -18999.86, 4),
        (3323, 2560, 280),
        (2.2, 1.625, 1.625),
        overlap_px=(80, 80),
        overlap_first=overlap_first,
    ).decode("latin-1")
    assert (text.index("Overlap") < text.index("\tX\t\r\n")) == overlap_first
    info = mi.parse_measurement_info(text)
    assert info.x.steps == 32 and info.y.steps == 4
    assert info.x.step == pytest.approx(440.78, abs=0.01)
    assert info.y.step == pytest.approx(4030.0)
    assert info.image_size_px == (280, 2560)
    # second index: x from the start; first index: y from the end
    assert info.stage_xy(0, 0) == pytest.approx((-16802.26, -18999.86))
    assert info.stage_xy(3, 31) == pytest.approx((-3138.02, -31089.86))


def test_single_row():
    text = measurement_info_text((0, 200, 3), (-5, -5, 1), SHAPE, SPACING)
    info = mi.parse_measurement_info(text.decode("latin-1"))
    assert info.y.step == 0 and info.stage_xy(0, 2) == (200, -5)
    with pytest.raises(mi.MeasurementInfoError, match="outside"):
        info.stage_xy(1, 0)


@pytest.mark.parametrize(
    "old, new, match",
    [
        ("Start pos", "Begin", "no entry 'xyz-Table / X / Start pos'"),
        ("Number steps\t3", "Number steps\tthree", "not a number"),
        ("Number steps\t3", "Number steps\t0", "0 steps"),
        ("End pos\t200", "End pos\t-200", "down to"),
        ("End pos\t200", "End pos\t0", "same position"),
    ],
)
def test_unusable_file(tmp_path, old, new, match):
    text = measurement_info_text((0, 200, 3), (-5, -5, 1), SHAPE, SPACING)
    a, b = text.decode("latin-1").split("\tX\t\r\n", 1)
    (tmp_path / mi.MEASUREMENT_INFO).write_bytes(
        (a + "\tX\t\r\n" + b.replace(old, new, 1)).encode("latin-1")
    )
    with pytest.raises(mi.MeasurementInfoError, match=match) as e:
        mi.read_measurement_info(tmp_path)
    assert str(tmp_path) in str(e.value)


def test_same_file_in_the_snakemake_pipeline():
    here = Path(mi.__file__)
    copy = Path(__file__).parents[2] / "workflow" / "lib" / "measurement_info.py"
    if not copy.exists():
        pytest.skip("not in a source checkout")
    assert copy.read_text() == here.read_text()


# ---- layout -----------------------------------------------------------------------


def test_positions_not_from_ome(narrow, caplog):
    src, truth = narrow
    layout = read_blaze_layout(src)
    np.testing.assert_allclose(layout.origins(), truth["true_origins"], atol=0.01)
    pos = layout.extra["positions"]
    assert pos["source"] == "measurementInfo" and pos["reason"] is None
    assert pos["overlap_px"] == {"x": 8.0, "y": 40.0}
    assert pos["ome"]["step_um"]["x"] == 80.0  # recorded, not used
    assert "the OME metadata has other tile positions" in caplog.text


def _broken(narrow, tmp_path, how):
    src = tmp_path / "tiles"
    shutil.copytree(narrow[0], src)
    path = src / mi.MEASUREMENT_INFO
    text = path.read_bytes()
    if how == "missing":
        path.unlink()
    elif how == "garbage":
        path.write_bytes(b"not this\r\n")
    elif how == "steps":  # 4 steps, but 3 columns of files
        path.write_bytes(text.replace(b"Number steps\t3", b"Number steps\t4"))
    elif how == "size":
        path.write_bytes(text.replace(b"Blaze X\t160 pixel", b"Blaze X\t280 pixel"))
    return src


@pytest.mark.parametrize(
    "how, match",
    [
        ("missing", "no measurementInfo.txt in"),
        ("garbage", "can't read the tile positions"),
        ("steps", "4 tiling steps in X, but the files have 3"),
        ("size", "280 pixels in X"),
    ],
)
def test_error_by_default_and_fallback(narrow, tmp_path, caplog, how, match):
    src = _broken(narrow, tmp_path, how)
    with pytest.raises(mi.MeasurementInfoError, match=match) as e:
        read_blaze_layout(src)
    assert "--allow-ome-positions" in str(e.value)
    caplog.clear()
    pos = read_blaze_layout(src, allow_ome=True).extra["positions"]
    assert pos["source"] == "ome-fallback" and match.split()[0] in pos["reason"]
    assert pos["overlap_px"]["x"] == 80.0
    assert "TILE POSITIONS ARE FROM THE OME METADATA" in caplog.text


def test_fallback_not_used_when_the_file_is_good(narrow):
    layout = read_blaze_layout(narrow[0], allow_ome=True)
    assert layout.extra["positions"]["source"] == "measurementInfo"


def test_folder_with_some_of_the_tiles(narrow, tmp_path):
    """Tiles pulled out of a larger scan: fine if the subset is asked for."""
    src = tmp_path / "some"
    shutil.copytree(narrow[0], src)
    for p in src.glob("*x 00]*"):
        p.unlink()
    with pytest.raises(mi.MeasurementInfoError, match="have 2 tile indices"):
        read_blaze_layout(src)
    sub = read_blaze_layout(src, subset_tiles_y=[1, 2])
    want = narrow[1]["true_origins"][[1, 2, 4, 5]]
    np.testing.assert_allclose(sub.origins(), want, atol=0.01)


def test_flag_and_config():
    parse = cli.build_parser().parse_args
    cfg = cli.resolve_config(parse(["run", "a", "b.ims", "--allow-ome-positions"]))
    assert cfg["import"]["positions_fallback"] == "ome"
    cfg = cli.resolve_config(parse(["run", "a", "b.ims"]))
    assert cfg["import"]["positions_fallback"] == "none"


# ---- whole runs -------------------------------------------------------------------


@pytest.mark.parametrize("overlapped", [False, True])
def test_run_with_narrow_overlap(narrow, make_cfg, tmp_path, overlapped):
    src, truth = narrow
    work, out = tmp_path / "work", tmp_path / "out.ome.zarr"
    cfg = make_cfg(**{"import.overlap": overlapped})
    pipeline.run_all(src, out, cfg, work=work)
    fused = zarr.open_group(str(out), mode="r")["0"]
    vol = truth["volume"]
    # 160 + 2 x 152 px, not the 160 + 2 x 80 of the OME metadata
    assert fused.shape[-1] == vol.shape[-1] == 464
    assert fused.shape[-2] == vol.shape[-2]

    reg = json.loads((work / "qc" / "registration.json").read_text())
    assert [(p["a"], p["b"]) for p in reg["narrow_pairs"]] == [
        (0, 1),
        (1, 2),
        (3, 4),
        (4, 5),
    ]
    assert {(p["a"], p["b"]) for p in reg["pairs"]} == {(0, 3), (1, 4), (2, 5)}
    assert all(p["kept"] for p in reg["pairs"])
    A = load_affines(work / "affines.npz", 6)
    assert np.abs(A[:, :3, 3]).max() < 0.6  # there is no jitter to correct

    # the seams between the columns: as bright as the tissue around them
    img = np.asarray(fused[0].reshape((-1,) + fused.shape[-3:])[0], float)
    prof = img[8:-8, 16:-16].mean((0, 1)) / vol[0, 8:-8, 16:-16].mean((0, 1))
    for x in (152, 304):
        seam = prof[x - 2 : x + 10]
        around = np.r_[prof[x - 14 : x - 2], prof[x + 10 : x + 22]]
        assert seam.min() > 0.85 * around.min(), prof[x - 14 : x + 22]

    summary, checks = _summary(work)
    assert checks["tile_positions_source"]["status"] == "pass"
    assert "not used" in checks["tile_positions_source"]["message"]
    assert checks["tile_overlap"]["status"] == "flag"
    assert checks["tile_overlap"]["details"]["overlap_px"] == {"x": 8.0, "y": 40.0}
    # relative to the real 8 um, not a nominal overlap
    disp = checks["tile_displacement"]
    assert disp["status"] == "pass" and disp["value"] < 0.2
    doc = json.loads((work / "qc" / "import.json").read_text())
    assert doc["positions"]["source"] == "measurementInfo"
    prov = json.loads((work / "qc" / "provenance.json").read_text())
    assert prov["tile_positions"] == doc["positions"]
    report = (tmp_path / "out_qc.html").read_text()
    assert "could not build this section" not in report
    assert "x 8 px, y 40 px" in report


def test_displacement_uses_the_real_overlap(narrow, make_cfg, tmp_path):
    from spimprep_core.qc.checks import check_displacement
    from spimprep_core.qc.data import WorkQC
    from spimprep_core.steps.register import save_affines

    layout = read_blaze_layout(narrow[0])
    layout.save(tmp_path)
    A = np.stack([np.eye(4)] * 6)
    A[1, 2, 3] = 6.0  # tile 1 moved by 6 um in x: most of an 8 um overlap
    save_affines(tmp_path / "affines.npz", A)
    c = check_displacement(WorkQC(tmp_path), {})
    assert c["status"] == "flag" and c["value"] == pytest.approx(0.75, abs=0.01)


def test_only_narrow_pairs(narrow, make_cfg, tmp_path):
    """One row: nothing to register, the stage positions stay."""
    cfg = make_cfg(**{"import.subset_tiles_x": [0]})
    pipeline.run_all(narrow[0], tmp_path / "o.ome.zarr", cfg, work=tmp_path / "w")
    A = load_affines(tmp_path / "w" / "affines.npz", 3)
    np.testing.assert_array_equal(A, np.stack([np.eye(4)] * 3))
    _, checks = _summary(tmp_path / "w")
    assert checks["registration_pairs"]["status"] == "flag"


def test_run_with_the_fallback(narrow, tmp_path, caplog):
    """Through the CLI: an error without the option; with it the (wrong) OME
    positions, warnings at the start and the end, and a QC flag."""
    src = _broken(narrow, tmp_path, "missing")
    args = ["run", str(src), str(tmp_path / "o.ome.zarr"), "-j", "2"]
    args += ["--work", str(tmp_path / "w"), "--no-flatfield", "--binning", "1"]
    args += ["--set", "import.mode=copy", "--set", "import.overlap=false"]
    with pytest.raises(mi.MeasurementInfoError, match="measurementInfo.txt"):
        cli.main(args)
    assert not (tmp_path / "o.ome.zarr").exists()
    caplog.clear()
    assert cli.main(args + ["--allow-ome-positions"]) == 0
    assert caplog.text.count("TILE POSITIONS ARE FROM THE OME METADATA") == 2
    fused = zarr.open_group(str(tmp_path / "o.ome.zarr"), mode="r")["0"]
    assert fused.shape[-1] == 160 + 2 * 80
    summary, checks = _summary(tmp_path / "w")
    assert "tile_positions_source" in summary["flags"]
    assert checks["tile_positions_source"]["value"] == "ome-fallback"
    doc = json.loads((tmp_path / "w" / "qc" / "import.json").read_text())
    assert doc["positions"]["source"] == "ome-fallback"
    prov = json.loads((tmp_path / "w" / "qc" / "provenance.json").read_text())
    assert prov["tile_positions"]["source"] == "ome-fallback"
    assert "ome-fallback" in (tmp_path / "o_qc.html").read_text()


def test_reusing_a_run_with_other_positions(narrow, make_cfg, tmp_path):
    """--reuse keeps the positions the transforms belong to; if those are not
    the source's (a run from before #137), the QC says so."""
    src = narrow[0]
    pipeline.run_all(src, tmp_path / "a.ome.zarr", make_cfg(), work=tmp_path / "wa")
    saved = tmp_path / "a_spimprep"
    old = TileLayout.load(saved)
    old.extra.pop("positions")
    for t in old.tiles:
        t.origin_um[2] = int(t.grid[1]) * 80.0
    old.save(saved)
    work = tmp_path / "wb"
    pipeline.run_all(
        src, tmp_path / "b.ome.zarr", make_cfg(), work=work, reuse=str(saved)
    )
    np.testing.assert_allclose(TileLayout.load(work).origins(), old.origins())
    summary, checks = _summary(work)
    assert "tile_positions_source" in summary["flags"]
    assert "up to 144 um" in checks["tile_positions_source"]["message"]


# ---- the Snakemake pipeline ----------------------------------------------------------


def test_snakemake_offsets(narrow, tmp_path, monkeypatch):
    workflow = Path(__file__).parents[2] / "workflow"
    if not (workflow / "lib" / "blaze_offsets.py").exists():
        pytest.skip("not in a source checkout")
    monkeypatch.syspath_prepend(str(workflow))
    from lib.blaze_offsets import split_narrow_pairs, tile_offsets
    from lib.measurement_info import MeasurementInfoError, read_measurement_info

    from spimprep_core.io.blaze import read_ome_xml

    src, truth = narrow
    ome = read_ome_xml(sorted(src.glob("*.tif"))[0])
    ys, xs = ["00", "01"], ["00", "01", "02"]

    def offsets(folder, tiles_y=xs, **kw):
        def read():
            return read_measurement_info(folder)

        return tile_offsets(ome, read, True, ys, tiles_y, ys, xs, ["00", "01"], **kw)

    o = offsets(src)
    assert len(o["lookup_tile_offset_x"]) == 12
    got = [
        (-o["lookup_tile_offset_y"][k], o["lookup_tile_offset_x"][k])
        for k in (f"tile-{t}_chan-01_z-0000" for t in range(6))
    ]
    np.testing.assert_allclose(got, truth["true_origins"][:, 1:], atol=0.01)
    assert o["tile_positions"]["source"] == "measurementInfo"
    wide, thin = split_narrow_pairs(got, (1.0, 1.0), (192, 160), 24)
    assert wide == [(0, 3), (1, 4), (2, 5)]
    assert {(0, 1), (1, 2), (3, 4), (4, 5)} <= set(thin)
    # a subset numbers its own tiles
    sub = offsets(src, tiles_y=["02"])
    assert sub["lookup_tile_offset_x"]["tile-1_chan-00_z-0000"] == 304.0

    with pytest.raises(MeasurementInfoError, match="--allow-ome-positions"):
        offsets(tmp_path)
    o = offsets(tmp_path, allow_ome=True)
    assert o["tile_positions"]["source"] == "ome-fallback"
    assert o["lookup_tile_offset_x"]["tile-1_chan-00_z-0000"] == 80.0
