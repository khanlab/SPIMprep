"""End-to-end on a synthetic Blaze acquisition with known ground truth."""

import json

import numpy as np
import pytest
import zarr

import spimprep_core
from spimprep_core import cli, events, pipeline, provenance
from spimprep_core.io import omezarr
from spimprep_core.io.imaris import read_provenance as read_ims_provenance
from spimprep_core.layout import TileLayout
from spimprep_core.steps.register import load_affines, save_affines


def column_profile_cv(tiles: np.ndarray) -> float:
    """Variation of the mean x-profile over tiles/planes (vignetting -> high)."""
    prof = tiles.astype(np.float64).mean(axis=tuple(range(tiles.ndim - 1)))
    return float(prof.std() / prof.mean())


def best_ncc(a, b, max_shift=4):
    from spimprep_core.normalize import best_shift_ncc

    return best_shift_ncc(a.astype(np.float32), b.astype(np.float32), max_shift)


def test_outputs_exist(run_dirs):
    work, out, _ = run_dirs
    for p in (
        "layout.json",
        "config.yaml",
        "raw.zarr",
        "affines.npz",
        "tilegains.npz",
        "qc/channelscores.json",
        "qc/tilegains.json",
        "qc/registration.json",
        "qc/fusionstats.json",
        "qc/provenance.json",
        "flatfield/channel-00/profiles.npz",
        "flatfield/channel-01/fit_info.json",
    ):
        assert (work / p).exists(), p
    assert not (work / "flatcorr.zarr").exists()  # applied on read
    raw = zarr.open_array(str(work / "raw.zarr"))
    assert raw.shards == (1, 1, 32, 128, 128) and raw.chunks == (1, 1, 8, 128, 128)


def test_flatfield_reduces_vignetting(run_dirs, make_cfg):
    from spimprep_core.steps.flatfield import tile_source

    work, _, _ = run_dirs
    raw = zarr.open_array(str(work / "raw.zarr"))[:, 0, ::4]
    src = tile_source(work, make_cfg())
    assert src.correction is not None
    corr = src.open()[:, 0, ::4]
    # tissue-only profile is dominated by vignetting (x edges ~35% darker)
    assert column_profile_cv(corr) < 0.5 * column_profile_cv(raw)


def test_registration_recovers_stage_jitter(run_dirs):
    work, _, truth = run_dirs
    layout = TileLayout.load(work)
    affines = load_affines(work / "affines.npz", layout.n_tiles)
    registered = layout.origins() + affines[:, :3, 3]  # translation-only
    true = truth["true_origins"]
    # compare relative positions (registration fixes the gauge, not the origin)
    err = (registered - registered[0]) - (true - true[0])
    stage_err = (truth["stage_origins"] - truth["stage_origins"][0]) - (true - true[0])
    spacing = truth["spacing"]
    assert np.abs(stage_err[:, 1:]).max() > 1.5 * spacing[1]  # jitter was there
    assert np.abs(err[:, 1:]).max() <= 1.0 * spacing[1], err


def test_fused_matches_ground_truth(run_dirs):
    work, out, truth = run_dirs
    g = zarr.open_group(str(out), mode="r")
    attrs = g.attrs.asdict()
    ms = attrs["multiscales"][0]
    assert len(ms["datasets"]) >= 2  # pyramid
    assert [c["label"] for c in attrs["omero"]["channels"]] == ["Abeta", "PI"]
    assert attrs["omero"]["channels"][0]["color"] == "00FF00"
    assert attrs["xyz_orientation"] == "RPI"
    fused = g["0"]
    tr = ms["datasets"][0]["coordinateTransformations"]
    scale = np.array(tr[0]["scale"][-3:])
    origin = np.array(tr[1]["translation"][-3:])
    np.testing.assert_allclose(scale, truth["spacing"])
    # ground truth volume sits at world origin 0 (tile 0 has no jitter)
    vol = truth["volume"]
    off = np.round((np.zeros(3) - origin) / scale).astype(int)
    z = vol.shape[1] // 2
    ny, nx = vol.shape[2:]
    f = np.asarray(fused[0, 0, z + off[0], off[1] : off[1] + ny, off[2] : off[2] + nx])
    # same footprint up to the registration gauge (a few pixels)
    ncc, dy, dx = best_ncc(f[8:-8, 8:-8], vol[0, z, 8:-8, 8:-8], max_shift=6)
    assert ncc > 0.9, (ncc, dy, dx)


def test_qc_contents(run_dirs):
    work, _, _ = run_dirs
    scores = json.loads((work / "qc/channelscores.json").read_text())
    assert scores["selected_name"] in ("Abeta", "PI")
    gains = json.loads((work / "qc/tilegains.json").read_text())
    for ch in gains["channels"].values():
        lo, hi = ch["gain_range"]
        assert 0.8 < lo <= hi < 1.25
    stats = json.loads((work / "qc/fusionstats.json").read_text())
    assert stats["backend"] == "numpy" and stats["n_blocks"] > 0


def test_provenance(run_dirs, synthetic):
    """qc/provenance.json and the OME-Zarr attrs: version, host, inputs with
    sizes, config and one record per step; config.yaml names the version."""
    work, out, _ = run_dirs
    src, _ = synthetic
    doc = json.loads((work / provenance.PROVENANCE_JSON).read_text())
    assert doc["spimprep_core"] == spimprep_core.__version__
    # later tests fuse from the same work directory and add steps
    assert [s["step"] for s in doc["steps"]][:4] == [
        "import",
        "flatfield",
        "register",
        "fuse",
    ]
    for rec in doc["steps"]:
        assert rec["seconds"] >= 0
        assert rec["host"]["cpus_available"] >= 1
        assert rec["software"]["packages"]["numpy"]
    inputs = doc["inputs"]
    on_disk = sorted(p for p in src.iterdir() if p.suffix == ".tif")
    assert inputs["n_files"] == len(on_disk) > 0
    assert inputs["total_bytes"] == sum(p.stat().st_size for p in on_disk)
    assert doc["config"]["import"]["channels"] == ["Abeta", "PI"]

    rec = omezarr.read_provenance(out)
    assert rec["spimprep_core"] == spimprep_core.__version__
    assert rec["inputs"]["n_files"] == inputs["n_files"]
    assert rec["steps"][-1]["outputs"]["ome_zarr"] == str(out)
    assert (
        (work / "config.yaml")
        .read_text()
        .startswith(f"# written by spimprep-core {spimprep_core.__version__}")
    )


def test_cli_steps_spawn(synthetic, tmp_path):
    """Per-step CLI with spawn workers (the macOS/Windows code path)."""
    src, _ = synthetic
    work, out = tmp_path / "w", tmp_path / "o.ome.zarr"
    events_file = tmp_path / "events.ndjson"
    common = [
        "--events",
        str(events_file),
        "-j",
        "2",
        "--start-method",
        "spawn",
        "--set",
        "flatfield.max_n_images=60",
        "--set",
        "fusion.output_chunksize={z: 32, y: 128, x: 128}",
        "--set",
        "flatfield.out_chunks=[32, 128, 128]",
        "--set",
        "import.shard_zyx=[32, 128, 128]",
        "--set",
        "intensity_normalization.z_bin=32",
    ]
    assert (
        cli.main(
            [
                "import",
                str(src),
                str(work),
                "--rescale",
                "1",
                "--tiles-x",
                "0",
                "1",
                "--tiles-y",
                "0",
                "1",
                *common,
            ]
        )
        == 0
    )
    assert cli.main(["flatfield", str(work), *common]) == 0
    assert cli.main(["register", str(work), "--binning", "2", *common]) == 0
    assert cli.main(["fuse", str(work), str(out), *common]) == 0
    # every command appended its events (spawned workers write none)
    evs = events.read(events_file)
    assert [e["state"] for e in evs if e["type"] == "state"] == ["done"] * 4
    ends = [e["step"] for e in evs if e["type"] == "step" and e["status"] == "end"]
    assert ends == ["import", "flatfield", "register", "fuse"]
    layout = TileLayout.load(work)
    assert layout.n_tiles == 4
    g = zarr.open_group(str(out), mode="r")
    assert g["0"].shape[1] == 2
    assert g["0"][0, 0].max() > 0


def test_fuse_imaris_outputs(run_dirs, tmp_path):
    """--format both: .ome.zarr + .ims with the same level 0; .ims only: the
    work-dir OME-Zarr is removed."""
    import h5py

    work, out, _ = run_dirs
    events_file = tmp_path / "events.ndjson"
    common = ["--set", "fusion.backend=numpy", "--ims-workers", "2"]
    common += ["--events", str(events_file)]
    base = tmp_path / "both"
    assert (
        cli.main(
            [
                "fuse",
                str(work),
                str(base),
                "--format",
                "ome_zarr",
                "--format",
                "imaris",
                *common,
            ]
        )
        == 0
    )
    zarr_out = tmp_path / "both.ome.zarr"
    fused = zarr.open_group(str(zarr_out), mode="r")["0"][0]  # (t, c, z, y, x)
    with h5py.File(tmp_path / "both.ims", "r") as f:
        for c in range(fused.shape[0]):
            d = f[f"DataSet/ResolutionLevel 0/TimePoint 0/Channel {c}/Data"]
            z, y, x = fused.shape[1:]
            np.testing.assert_array_equal(d[:z, :y, :x], fused[c])
        names = [
            f[f"DataSetInfo/Channel {c}"].attrs["Name"].tobytes().decode()
            for c in range(fused.shape[0])
        ]
        assert names == ["Abeta", "PI"]
        info = f["DataSetInfo/SPIMprep"].attrs
        assert info["Version"].tobytes().decode() == spimprep_core.__version__
    evs = events.read(events_file)
    slabs = [e for e in evs if e["type"] == "progress" and e["step"] == "imaris"]
    assert slabs and slabs[-1]["unit"] == "slabs"
    assert slabs[-1]["done"] == slabs[-1]["total"] > 0
    ims_rec = read_ims_provenance(tmp_path / "both.ims")
    zarr_rec = omezarr.read_provenance(zarr_out)
    assert ims_rec["steps"][-1]["step"] == "fuse"
    assert ims_rec["steps"] == zarr_rec["steps"]
    assert ims_rec["steps"][-1]["outputs"]["imaris"] == str(tmp_path / "both.ims")

    only = tmp_path / "only.ims"
    assert cli.main(["fuse", str(work), str(only), *common]) == 0
    assert only.exists()
    assert not (tmp_path / "only.ome.zarr").exists()
    assert not (work / pipeline.FUSED_WORK_ZARR).exists()


def test_fuse_roi_and_full_matrix_match_full_output(run_dirs, tmp_path):
    """fusion.roi gives the matching crop of the full output, and fusing with
    the full-matrix resampling path and over all tiles per block (the
    multiview-stitcher defaults) gives the same voxels as the defaults here."""
    work, out, _ = run_dirs
    full = zarr.open_group(str(out), mode="r")["0"][0]  # (c, z, y, x)
    z0, y0, y1 = 2, 8, 8 + full.shape[2] // 2
    roi = tmp_path / "roi.ome.zarr"
    args = [
        "fuse",
        str(work),
        str(roi),
        "--set",
        "fusion.backend=numpy",
        "--set",
        f"fusion.roi={{z: [{z0}, null], y: [{y0}, {y1}]}}",
        "--set",
        "fusion.method=multiview-stitcher",
        "--set",
        "fusion.diagonal_resampling=false",
        "--set",
        "fusion.tile_filter=false",
        "-j",
        "2",
    ]
    assert cli.main(args) == 0
    stats = json.loads((work / "qc" / "fusionstats.json").read_text())
    assert stats["method"] == "multiview-stitcher"
    assert stats["diagonal_resampling"] is False
    assert stats["tile_filter"] is False
    cropped = zarr.open_group(str(roi), mode="r")["0"][0]
    assert cropped.shape == (full.shape[0], full.shape[1] - z0, y1 - y0, full.shape[3])
    np.testing.assert_array_equal(cropped[:], full[:, z0:, y0:y1])


def test_fusion_workers_use_tile_filter_and_cache(run_dirs, tmp_path):
    """The pool workers (not only the parent) run the tile-filtered block
    function, and the chunk cache is hit."""
    work, _, _ = run_dirs
    out = tmp_path / "cached.ome.zarr"
    args = [
        "fuse",
        str(work),
        str(out),
        "--set",
        "fusion.backend=numpy",
        "--set",
        "fusion.method=multiview-stitcher",
        "--set",
        "fusion.chunk_cache_mb=256",
        "--set",
        "fusion.block_run=4",
        # explicit: spimprep fuse saves --set values in WORK/config.yaml, and
        # an earlier test turned the filter off
        "--set",
        "fusion.tile_filter=true",
        "-j",
        "2",
    ]
    assert cli.main(args) == 0
    ws = json.loads((work / "qc" / "fusionstats.json").read_text())["worker_stats"]
    assert ws["pids"] >= 1
    assert ws["tile_filtered_blocks"] > 0
    assert ws["chunk_cache_hits"] > 0


def test_pyramid_level1_in_workers_matches_multiview_stitcher(run_dirs, tmp_path):
    """Writing level 1 from the fusion workers gives the same store (all
    levels, chunking and metadata) as multiview-stitcher's pyramid."""
    work, _, _ = run_dirs
    outs = {}
    for mode in ("mvs", "workers"):
        outs[mode] = tmp_path / f"{mode}.ome.zarr"
        args = [
            "fuse",
            str(work),
            str(outs[mode]),
            "--set",
            "fusion.backend=numpy",
            "--set",
            f"fusion.pyramid_level1={mode}",
            "--set",
            "fusion.method=multiview-stitcher",
            "--set",
            "fusion.tile_filter=true",
            "-j",
            "2",
        ]
        assert cli.main(args) == 0
        stats = json.loads((work / "qc" / "fusionstats.json").read_text())
        assert stats["pyramid_level1"] == mode
    a = zarr.open_group(str(outs["mvs"]), mode="r")
    b = zarr.open_group(str(outs["workers"]), mode="r")
    # same metadata except the provenance record (timings, outputs)
    attrs_a, attrs_b = dict(a.attrs), dict(b.attrs)
    assert (
        attrs_a.pop("spimprep")["spimprep_core"]
        == attrs_b.pop("spimprep")["spimprep_core"]
    )
    assert attrs_a == attrs_b
    levels = [d["path"] for d in a.attrs["multiscales"][0]["datasets"]]
    assert len(levels) >= 2
    for lv in levels:
        assert a[lv].shape == b[lv].shape and a[lv].chunks == b[lv].chunks
        np.testing.assert_array_equal(a[lv][:], b[lv][:])


@pytest.mark.parametrize("level1", ["workers", "mvs"])
def test_translation_fusion_matches_multiview_stitcher(run_dirs, tmp_path, level1):
    """The translation-only fusion gives the same store as multiview-stitcher's
    fusion (all levels, with sub-voxel shifts added to the registration's), with
    the chunk cache on and off."""
    import shutil

    work = tmp_path / "work"
    shutil.copytree(run_dirs[0], work, symlinks=True)
    n = TileLayout.load(work).n_tiles
    affines = load_affines(work / "affines.npz", n)
    assert np.allclose(affines[:, :3, :3], np.eye(3))
    # the synthetic tiles are cut on whole pixels: exercise the interpolation
    affines[:, :3, 3] += np.random.default_rng(0).uniform(-0.45, 0.45, (n, 3))
    save_affines(work / "affines.npz", affines)
    outs = {}
    # cache units: stored chunks or shards; tasks: single level-1 groups or
    # boxes of them swept along y or x (issue #116)
    for method, cache, unit, groups, sweep in (
        ("multiview-stitcher", 0, "chunk", "[1,1,1]", "y"),
        ("translation", 0, "chunk", "[1,1,1]", "y"),
        ("translation", 64, "shard", "[1,1,1]", "y"),
        ("translation", 64, "chunk", "[1,2,3]", "y"),
        ("translation", 1, "chunk", "[2,3,2]", "x"),
    ):
        key = f"{method}-{cache}-{unit}-{groups}-{sweep}"
        outs[key] = tmp_path / f"{key}.ome.zarr"
        args = ["fuse", str(work), str(outs[key]), "-j", "2"]
        for kv in (
            "fusion.backend=numpy",
            f"fusion.method={method}",
            f"fusion.pyramid_level1={level1}",
            f"fusion.chunk_cache_mb={cache}",
            f"fusion.cache_unit={unit}",
            f"fusion.task_groups={groups}",
            f"fusion.task_sweep={sweep}",
            "fusion.tile_filter=true",
        ):
            args += ["--set", kv]
        assert cli.main(args) == 0
        stats = json.loads((work / "qc" / "fusionstats.json").read_text())
        assert stats["method"] == method
        if method == "translation":
            assert stats["worker_stats"]["translation_tile_blocks"] > 0
    ref = [k for k in outs if k.startswith("multiview-stitcher")][0]
    a = zarr.open_group(str(outs[ref]), mode="r")
    levels = [d["path"] for d in a.attrs["multiscales"][0]["datasets"]]
    for key in [k for k in outs if k != ref]:
        b = zarr.open_group(str(outs[key]), mode="r")
        assert [d["path"] for d in b.attrs["multiscales"][0]["datasets"]] == levels
        for lv in levels:
            assert a[lv].shape == b[lv].shape and a[lv].chunks == b[lv].chunks
            np.testing.assert_array_equal(a[lv][:], b[lv][:])


def test_translation_method_falls_back_on_rotation(run_dirs, tmp_path):
    """auto uses multiview-stitcher when an affine rotates; translation then
    refuses."""
    work, _, _ = run_dirs
    rot = tmp_path / "work"
    import shutil

    shutil.copytree(work, rot, symlinks=True)
    n = TileLayout.load(rot).n_tiles
    aff = load_affines(rot / "affines.npz", n)
    a = np.deg2rad(0.5)
    aff[0, 1:3, 1:3] = [[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]]
    np.savez(rot / "affines.npz", **{f"tile_{i}": aff[i] for i in range(n)})
    base = ["fuse", str(rot), str(tmp_path / "o.ome.zarr"), "-j", "2"]
    base += ["--set", "fusion.backend=numpy"]
    assert cli.main(base + ["--set", "fusion.method=auto"]) == 0
    stats = json.loads((rot / "qc" / "fusionstats.json").read_text())
    assert stats["method"] == "multiview-stitcher"
    with pytest.raises(ValueError, match="rotation"):
        cli.main(base + ["--set", "fusion.method=translation"])


def test_written_corrected_tiles_give_the_same_output(run_dirs, make_cfg, tmp_path):
    """flatfield.write_corrected: flatcorr.zarr holds the values applied on
    read, and fusing from it gives the same image."""
    import shutil

    from spimprep_core.steps.flatfield import tile_source

    work, out, _ = run_dirs
    w2 = tmp_path / "work"
    shutil.copytree(work, w2)
    cfg = make_cfg(**{"flatfield.write_corrected": True})
    lazy = tile_source(w2, make_cfg()).open()[:]
    pipeline.run_flatfield(w2, cfg, fit=False, apply=True)
    src = tile_source(w2, cfg)
    assert src.path.endswith("flatcorr.zarr") and src.correction is None
    np.testing.assert_array_equal(src.open()[:], lazy)
    out2 = tmp_path / "out.ome.zarr"
    pipeline.run_fuse(w2, out2, cfg)
    a = zarr.open_group(str(out), mode="r")["0"][:]
    b = zarr.open_group(str(out2), mode="r")["0"][:]
    np.testing.assert_array_equal(a, b)
