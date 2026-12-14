"""import.overlap: flatfield fit and registration alongside the import give the
same results as the steps run one after another."""

import json
import multiprocessing as mp

import numpy as np
import pytest
import zarr

from spimprep_core import pipeline


def _artefacts(work) -> dict:
    out = {}
    for name in ("affines.npz", "tilegains.npz"):
        with np.load(work / name) as z:
            out[name] = {k: z[k] for k in z.files}
    for d in sorted((work / "flatfield").glob("channel-*")):
        with np.load(d / "profiles.npz") as z:
            out[d.name] = {k: z[k] for k in z.files}
    out["scores"] = json.loads((work / "qc" / "channelscores.json").read_text())
    reg = json.loads((work / "qc" / "registration.json").read_text())
    reg.pop("seconds", None)
    reg.pop("pairwise_precomputed", None)
    out["registration"] = reg
    out["raw"] = zarr.open_array(str(work / "raw.zarr"), mode="r")[:]
    return out


def _assert_same(a: dict, b: dict) -> None:
    assert a.keys() == b.keys()
    for k in a:
        if isinstance(a[k], dict) and all(
            isinstance(v, np.ndarray) for v in a[k].values()
        ):
            assert a[k].keys() == b[k].keys(), k
            for kk in a[k]:
                np.testing.assert_array_equal(a[k][kk], b[k][kk], err_msg=k)
        elif isinstance(a[k], np.ndarray):
            np.testing.assert_array_equal(a[k], b[k], err_msg=k)
        else:
            assert a[k] == b[k], k


def _steps(src, work, cfg, overlapped: bool):
    if overlapped:
        _, pre = pipeline.run_import_overlapped(src, work, cfg)
        pipeline.run_flatfield(work, cfg, fit=False)
        pipeline.run_register(work, cfg, pre=pre)
        return pre
    pipeline.run_import(src, work, cfg)
    pipeline.run_flatfield(work, cfg)
    pipeline.run_register(work, cfg)
    return None


def test_overlapped_run_gives_the_same_outputs(run_dirs, synthetic, make_cfg, tmp_path):
    """`run` with import.overlap: every intermediate and the fused image are
    identical to the plain run's; all pairs were registered during the
    import."""
    src, _ = synthetic
    work0, out0, _ = run_dirs
    work, out = tmp_path / "work", tmp_path / "out.ome.zarr"
    pipeline.run_all(src, out, make_cfg(**{"import.overlap": True}), work=work)
    _assert_same(_artefacts(work0), _artefacts(work))
    a = zarr.open_group(str(out0), mode="r")["0"][:]
    b = zarr.open_group(str(out), mode="r")["0"][:]
    np.testing.assert_array_equal(a, b)
    reg = json.loads((work / "qc" / "registration.json").read_text())
    pre = reg["pairwise_precomputed"]
    assert pre["computed"] == 0 and pre["precomputed"] > 0
    stats = json.loads((work / "qc" / "overlap.json").read_text())
    assert stats["pairs_computed"] >= pre["precomputed"]
    assert not (work / "prefetch.zarr").exists()
    timings = json.loads((work / "qc" / "timings.json").read_text())
    assert timings["flatfield fit"]["during_import"] is True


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
def test_overlapped_background_check(synthetic, make_cfg, tmp_path, start_method):
    """With the background check on (and a dark tile excluded or not), the
    tile means, included tiles and registration are the same; under spawn too
    (macOS, Windows)."""
    src, _ = synthetic
    cfg = make_cfg(
        **{
            "registration.exclude_background_min_tiles": 1,
            "start_method": start_method,
        }
    )
    _steps(src, tmp_path / "a", cfg, overlapped=False)
    pre = _steps(src, tmp_path / "b", cfg, overlapped=True)
    a, b = _artefacts(tmp_path / "a"), _artefacts(tmp_path / "b")
    _assert_same(a, b)
    assert "tile_means" in b["registration"]
    assert len(pre.tile_means) == len(b["registration"]["included"])


def test_plane_source_reads_like_tile_array(run_dirs, make_cfg, tmp_path):
    """PlaneSource gives TileArray's values (flatfield applied) for the planes
    it holds, with strided y/x and int or slice indices."""
    from spimprep_core.steps.flatfield import tile_source
    from spimprep_core.tiles import PlaneSource
    from spimprep_core.zarr_utils import create_array

    work = run_dirs[0]
    src = tile_source(work, make_cfg())
    a = src.open()
    n_t, n_c, n_z, n_y, n_x = a.shape
    index = [(0, 3), (2, 0), (2, n_z - 1), (5, 17)]
    store = create_array(
        tmp_path / "p.zarr", (len(index), n_c, n_y, n_x), (1, n_c, n_y, n_x)
    )
    raw = zarr.open_array(str(work / "raw.zarr"), mode="r")
    for k, (t, z) in enumerate(index):
        store[k] = raw[t, :, z]
    p = PlaneSource(
        path=src.path,
        correction=src.correction,
        planes=str(tmp_path / "p.zarr"),
        index=tuple(index),
        shape=a.shape,
    ).open()
    keys = [
        (0, slice(None), 3, slice(None, None, 8), slice(None, None, 8)),
        (2, 1, n_z - 1, slice(5, 60, 3), slice(7, 100)),
        (5, slice(None), slice(17, 18), slice(None), slice(None, None, 2)),
        (slice(2, 3), slice(0, 1), slice(0, 1), slice(10, 20), 4),
    ]
    for k in keys:
        np.testing.assert_array_equal(p[k], a[k])
    with pytest.raises(KeyError):
        p[1, :, 0]


def test_network_storage_detection(monkeypatch, tmp_path):
    """Mount table parsing (Linux, macOS) and import.overlap auto/true/false."""
    from spimprep_core.steps import overlap

    linux = (
        "/dev/sda1 / ext4 rw 0 0\n"
        "server:/export /nfs/data nfs4 rw 0 0\n"
        "/dev/md0 /nfs/data/local xfs rw 0 0\n"
        "//srv/share /mnt/my\\040share cifs rw 0 0\n"
    )
    m = overlap._linux_mounts(linux)
    assert overlap._mount_fstype("/nfs/data/brain/a.tif", m) == "nfs4"
    assert overlap._mount_fstype("/nfs/data/local/x", m) == "xfs"
    assert overlap._mount_fstype("/nfs/database", m) == "ext4"
    assert overlap._mount_fstype("/mnt/my share/b", m) == "cifs"
    mac = (
        "/dev/disk3s1s1 on / (apfs, sealed, local, read-only, journaled)\n"
        "//user@srv/lab on /Volumes/lab (smbfs, nodev, nosuid, mounted by u)\n"
    )
    m = overlap._macos_mounts(mac)
    assert overlap._mount_fstype("/Volumes/lab/brain", m) == "smbfs"
    assert overlap._mount_fstype("/Users/u/brain", m) == "apfs"

    cfg = {"import": {"overlap": "auto"}}
    monkeypatch.setattr(overlap, "is_network_path", lambda p: True)
    assert overlap.enabled(cfg, tmp_path)
    monkeypatch.setattr(overlap, "is_network_path", lambda p: False)
    assert not overlap.enabled(cfg, tmp_path)
    monkeypatch.setattr(overlap, "is_network_path", lambda p: None)
    assert not overlap.enabled(cfg, tmp_path)
    assert overlap.enabled({"import": {"overlap": True}}, tmp_path)
    assert not overlap.enabled({"import": {"overlap": False}}, tmp_path)
    assert not overlap.enabled({"import": {}}, None)  # auto without a source
    with pytest.raises(ValueError):
        overlap.enabled({"import": {"overlap": "sometimes"}}, tmp_path)


def test_network_storage_on_this_machine(tmp_path):
    """The real detection runs here and gives a bool or None."""
    from spimprep_core.steps.overlap import is_network_path

    assert is_network_path(tmp_path) in (True, False, None)
