"""Image-quality QC: measurements recover known defects in synthetic tiles."""

import json
import shutil

import numpy as np
import pytest
from scipy import ndimage as ndi

from spimprep_core import pipeline, qc
from spimprep_core.qc import imagemetrics as im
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
    for part in ("Z sharpness across x", "Shift between channels", "Stripes"):
        assert f"<h3>{part}</h3>" in html, part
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


# ---------------------------------------------------------------------------
# metrics on blocks with a known answer
# ---------------------------------------------------------------------------

SP = (4.0, 1.625, 1.625)


def _points(shape, density, seed):
    return (np.random.default_rng(seed).random(shape) < density).astype(np.float32)


def _blur(points, sigma, peak=4000):
    x = ndi.gaussian_filter(points, sigma)
    return x * (peak / x.max())


def _noisy(x, seed=0, background=300, sd=10):
    n = np.random.default_rng(seed).normal(0, sd, x.shape)
    return np.clip(background + x + n, 0, 65535).astype(np.uint16)


def test_spot_widths():
    sigma = (1.8, 1.2, 1.2)
    x = _noisy(_blur(_points((64, 148, 148), 2e-4, 1), sigma))
    at, w = im.spot_widths(x, SP, 65535)
    assert len(at) > 40
    want = [s * im.FWHM_PER_SIGMA * d for s, d in zip(sigma, SP)]
    np.testing.assert_allclose(np.nanmedian(w, axis=0), want, rtol=0.03)
    # saturated spots have a flat top: left out
    at2, _ = im.spot_widths(x, SP, int(x[tuple(at[0])]))
    assert len(at2) == len(at) - 1
    # nothing to measure
    assert len(im.spot_widths(_noisy(np.zeros((64, 148, 148))), SP)[0]) == 0
    assert len(im.spot_widths(x[:8], SP)[0]) == 0  # thinner than a profile


def test_spot_widths_match_mind_spim_qc():
    """The fit gives what mind-spim-qc's fitGaussian1d gives (values computed
    with it, src/analysis/psf.ts)."""
    p = [101, 98, 120, 260, 700, 1000, 640, 230, 118, 99, 103]
    assert im.fit_gaussian1d(p, 5) == pytest.approx(1.0450495875424717, rel=1e-9)
    assert im.fit_gaussian1d([1, 2, 3, 4, 5, 6, 7], 3) is None
    assert im.profile_radius(SP) == (8, 10) and im.cell_size(SP) == (64, 148, 148)


def test_channel_shifts():
    a = _blur(_points((64, 200, 160), 2e-4, 2), (1, 1.2, 1.2))
    other = _blur(_points(a.shape, 2e-4, 3), (1, 1.2, 1.2))
    shift = np.array([1.5, -3.3, 2.6])
    # half of what the other stain shows is shared with the first
    b = ndi.shift(a, shift, order=1) / 3 + other / 3
    ref = _noisy(a)
    good, unrelated, flat = im.channel_shifts(
        ref, [_noisy(b, 1, 150), _noisy(other, 2), np.full(a.shape, 7, np.uint16)], SP
    )
    np.testing.assert_allclose(good[0], shift * SP, atol=0.4)
    assert good[1] > iq.MIN_NCC and good[2] > iq.MIN_DISTINCT
    assert unrelated[1] < iq.MIN_NCC and unrelated[2] < iq.MIN_DISTINCT
    assert flat is None


def test_channel_shift_needs_agreement():
    good = [(np.array([2.0, 0.1 * k, 0.0]), 0.4, 2.0) for k in range(8)]
    chance = [
        (np.array([40.0 * (-1) ** k, 9.0 * k, -20.0]), 0.2, 1.4) for k in range(8)
    ]
    weak = [(np.array([30.0, 0.0, 0.0]), 0.02, 1.0), None]
    s = iq.channel_shift(range(13), good + chance[:3] + weak, "A")
    assert s["measurable"] and (s["n_reliable"], s["n_blocks"]) == (11, 13)
    assert s["shift_um_zyx"][0] == 2.0
    s = iq.channel_shift(range(8), chance, "A")
    assert not s["measurable"] and "disagree" in s["reason"]


def _striped(contrast, n=24, side=224, seed=0):
    rng = np.random.default_rng(seed)
    texture = ndi.gaussian_filter(rng.standard_normal((n, side, side)), (0, 2, 2))
    stripes = ndi.gaussian_filter1d(rng.standard_normal((n, side, 1)), 3, axis=1)
    x = 800 * (1 + 0.1 * texture / texture.std())
    clean = x + rng.normal(0, 12, x.shape)
    return clean, clean * (1 + contrast * stripes / stripes.std())


def test_stripes_and_detail():
    def measure(images):
        s = iq.stripe_summary(
            [[im.stripes(i, SP[2])] for i in images],
        )
        return s["stripe_contrast"], s["detail_contrast"]

    got = []
    for contrast in (0.0, 0.03, 0.1):
        clean, x = _striped(contrast)
        got.append(measure(x)[0])
    assert got[0] < 0.01
    assert got[1] == pytest.approx(0.03, rel=0.35)
    assert got[2] == pytest.approx(0.1, rel=0.35)
    # stripes along y are not light-sheet stripes
    assert measure(x.transpose(0, 2, 1))[0] < 0.01
    # crossing at small angles, as with multi-angle illumination
    tilted = np.stack([ndi.rotate(i, 8, reshape=False, mode="reflect") for i in x])
    assert measure(tilted)[0] == pytest.approx(got[2], rel=0.2)
    # nor is a tile that is brighter in the middle (the light sheet's profile)
    profile = 1 - 0.4 * np.linspace(-1, 1, x.shape[-1]) ** 2
    assert measure(x * profile)[0] == pytest.approx(got[2], rel=0.1)
    # removing them lowers the contrast and keeps the detail; smoothing them
    # away loses it
    stripes, detail = measure(x)
    c0, d0 = measure(clean)
    assert c0 < 0.2 * stripes and d0 == pytest.approx(detail, rel=0.05)
    c1, d1 = measure(ndi.gaussian_filter1d(x, 12, axis=1))
    assert c1 < 0.5 * stripes and d1 < 0.5 * detail


# ---------------------------------------------------------------------------
# a scan with a blur gradient, a channel shift and stripes
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def defects(tmp_path_factory):
    """1 x 6 tiles, 3 channels: spots whose z blur doubles from the first tile
    to the last (all channels); channel 1 displaced by (2, -3, 4) voxels;
    channel 2 with 10% stripes along x and nothing in common with channel 0."""
    nz, ny, nx, n = 64, 224, 224, 6
    shift = (2, -3, 4)
    tiles, stage = {}, {}
    for k in range(n):
        # each tile its own tissue: only the measurements inside tiles matter
        pts = _points((nz, ny, nx), 3e-4, 10 + k)
        sigma = (1.5 * (1 + k / (n - 1)), 1.2, 1.2)
        a = _blur(pts, sigma)
        b = _blur(np.roll(pts, shift, (0, 1, 2)), sigma)
        c = _blur(_points((nz, ny, nx), 3e-4, 50 + k), sigma)
        rng = np.random.default_rng(k)
        s = ndi.gaussian_filter1d(rng.standard_normal((nz, ny, 1)), 3, axis=1)
        x = [_noisy(a, 1), _noisy(b, 2), _noisy((c + 1500) * (1 + 0.1 * s / s.std()))]
        key = ("00", f"{k:02d}")
        tiles[key], stage[key] = np.stack(x), (k * nx * SP[2], 0.0)
    out = tmp_path_factory.mktemp("defects") / "blaze"
    write_blaze_dataset(out, tiles, stage, SP)
    return out, np.array(shift) * SP


@pytest.mark.parametrize("mode", ["copy", "direct"])
def test_defects_recovered(defects, make_cfg, tmp_path, mode):
    src, shift = defects
    cfg = make_cfg(
        **{
            "import.mode": mode,
            "import.channels": ["A", "B", "C"],
            "qc.image_quality.x_bins": 6,
            "qc.image_quality.min_tissue": 0.0,
        }
    )
    pipeline.run_import(src, tmp_path, cfg)
    ch = iq.run(tmp_path, cfg)["channels"]
    for name in "ABC":
        z = ch[name]["z_sharpness"]
        assert z["measurable"] and len(z["profile"]) == 6
        # sigma 1.5 to 3 planes of 4 um
        got = [b["z_fwhm_um"]["median"] for b in z["profile"]]
        want = 1.5 * SP[0] * im.FWHM_PER_SIGMA * (1 + np.arange(6) / 5)
        np.testing.assert_allclose(got, want, rtol=0.12)
        assert z["z_fwhm_um"]["worst_best_ratio"] == pytest.approx(2, rel=0.15)
        assert z["xy_fwhm_um"]["worst_best_ratio"] < 1.15
    assert "channel_shift" not in ch["A"]  # the reference
    b, c = ch["B"]["channel_shift"], ch["C"]["channel_shift"]
    assert b["reference"] == "A" and b["measurable"]
    np.testing.assert_allclose(b["shift_um_zyx"], shift, atol=0.5)
    assert max(b["spread_um_zyx"]) < 0.5 and len(b["tiles"]) == 6
    assert not c["measurable"] and c["reason"] and "shift_um_zyx" not in c
    contrast = {n: ch[n]["stripes"]["stripe_contrast"] for n in "ABC"}
    assert contrast["C"] > 0.04 and contrast["C"] > 3 * contrast["A"]


def test_z_sharpness_within_tiles():
    """A light-sheet focus at the edge of the tiles on one side of the sample
    and at the middle on the other: seen within the tiles, and the profile
    across the sample does not zig-zag with it."""
    rng = np.random.default_rng(0)
    centres = np.repeat(np.arange(12) * 300.0, 400)
    u = rng.random(centres.size)
    low = centres < 1650
    z = np.where(low, 12 + 16 * (1 - u), 10 + 4 * np.abs(2 * u - 1))
    fwhm = np.column_stack([z, np.full((z.size, 2), 6.0)])
    edges = iq._x_edges(centres, {"x_bins": 5})
    s = iq.z_sharpness(centres, u, fwhm, edges)
    side = {
        k: [q["z_fwhm_um"]["median"] for q in v["parts"]]
        for k, v in s["within_tile"].items()
    }
    np.testing.assert_allclose(side["low_x"], [26, 22, 18, 14], atol=0.5)
    np.testing.assert_allclose(side["high_x"], [13, 11, 11, 13], atol=0.5)
    got = [b["z_fwhm_um"]["median"] for b in s["profile"]]
    np.testing.assert_allclose(got[:2], 20, atol=1)
    np.testing.assert_allclose(got[-2:], 12, atol=1)
    # fewer tile columns than bins: one bin per column
    assert len(iq._x_edges(np.array([0.0, 300.0, 300.0]), {"x_bins": 12})) == 3
    few = iq.z_sharpness(centres[:9], u[:9], fwhm[:9], edges)
    assert not few["measurable"] and few["reason"]


def test_no_spots(make_cfg, tmp_path):
    """Smooth tissue: not measurable, and the report says so."""
    x = np.random.default_rng(0).normal(500, 10, (2, 40, 96, 96)).astype(np.uint16)
    src = tmp_path / "blaze"
    write_blaze_dataset(src, {("00", "00"): x}, {("00", "00"): (0.0, 0.0)}, SP)
    cfg = make_cfg()
    work = tmp_path / "work"
    pipeline.run_import(src, work, cfg)
    qc.run(work, cfg=cfg)
    for v in _load(work)["channels"].values():
        assert not v["z_sharpness"]["measurable"] and v["z_sharpness"]["reason"]
    assert "not measurable" in (work / "qc" / "report.html").read_text()
