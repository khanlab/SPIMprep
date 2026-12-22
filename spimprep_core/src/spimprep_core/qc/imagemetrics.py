"""Image-quality metrics of image blocks (numpy arrays in, numbers out).

- Spot widths: mind-spim-qc's src/analysis/psf.ts, ported step by step so the
  numbers can be compared: spots are local maxima of the lightly smoothed block
  among its brightest voxels, and a Gaussian is fitted to the raw profile along
  each axis (weighted log-parabola). SPIMquant's puncta_fwhm uses the same idea
  with other spot criteria and a half-maximum crossing instead of a fit.
- channel_shifts and stripes are new here.

Arrays are z, y, x (or y, x); the light sheet travels along x.
"""

from __future__ import annotations

import math

import numpy as np
from scipy import fft as sfft
from scipy import ndimage as ndi

FWHM_PER_SIGMA = 2 * math.sqrt(2 * math.log(2))


# ---------------------------------------------------------------------------
# spot widths (psf.ts)
# ---------------------------------------------------------------------------


def profile_radius(spacing) -> tuple[int, int]:
    """Half-length of the profiles in voxels, z and x-y: 30 um along z and 15 um
    in x-y, within limits (psfOptionsFor)."""

    def clamp(v, lo, hi):
        return int(min(hi, max(lo, v)))

    return (
        clamp(math.ceil(30 / spacing[0]), 5, 16),
        clamp(math.ceil(15 / spacing[1]), 5, 12),
    )


def cell_size(spacing) -> tuple[int, int, int]:
    """Size of the blocks mind-spim-qc measures spots in (psfBlockSize): the
    brightness threshold is relative to the block, so it matters."""
    rz, rxy = profile_radius(spacing)
    return max(64, 2 * rz + 24), 2 * rxy + 128, 2 * rxy + 128


def fit_gaussian1d(profile, center: int) -> float | None:
    """Sigma (in samples) of a peaked profile, or None (fitGaussian1d): fitted to
    the points above a quarter of the peak around the centre."""
    p = [float(v) for v in profile]
    n = len(p)
    bg = min((p[0] + p[1]) / 2, (p[-1] + p[-2]) / 2)
    peak = p[center] - bg
    if not peak > 0:
        return None
    lo = hi = center
    while lo > 0 and p[lo - 1] - bg > 0.25 * peak:
        lo -= 1
    while hi < n - 1 and p[hi + 1] - bg > 0.25 * peak:
        hi += 1
    # must fall below a quarter of the peak on both sides within the profile
    if lo == 0 or hi == n - 1:
        return None
    if hi - lo < 2:
        lo, hi = center - 1, center + 1
    s = [0.0] * 5
    t = [0.0] * 3
    for i in range(lo, hi + 1):
        y = p[i] - bg
        if y <= 0:
            continue
        x, w, ly = i - center, y * y, math.log(y)
        for k in range(5):
            s[k] += w * x**k
        for k in range(3):
            t[k] += w * ly * x**k

    def det(a, b, c, d, e, f, g, h, i):
        return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

    d = det(s[0], s[1], s[2], s[1], s[2], s[3], s[2], s[3], s[4])
    if not d:
        return None
    b = det(s[0], t[0], s[2], s[1], t[1], s[3], s[2], t[2], s[4]) / d
    c = det(s[0], s[1], t[0], s[1], s[2], t[1], s[2], s[3], t[2]) / d
    if not c < 0:
        return None
    sigma = math.sqrt(-1 / (2 * c))
    if not math.isfinite(sigma) or abs(-b / (2 * c)) > 1.5:
        return None
    return sigma


def find_spots(block, radius, percentile=99.5, max_spots=300) -> np.ndarray:
    """(n, 3) positions of local maxima of the lightly smoothed block above a
    percentile, brightest first, kept a profile half-length apart (findSpots)."""
    rz, rxy = radius
    if any(n <= 2 * r for n, r in zip(block.shape, (rz, rxy, rxy))):
        return np.zeros((0, 3), int)
    s = 0.7
    smooth = ndi.gaussian_filter(
        block.astype(np.float32), s, mode="nearest", truncate=math.ceil(3 * s) / s
    )
    sample = np.sort(smooth.reshape(-1)[:: max(1, smooth.size // 200000)])
    threshold = sample[int(percentile / 100 * (sample.size - 1))]
    med = sample[sample.size // 2]
    inner = tuple(slice(r, n - r) for r, n in zip((rz, rxy, rxy), smooth.shape))
    v = smooth[inner]
    peaks = (v >= threshold) & (v > 1.5 * med)
    if not peaks.any():
        return np.zeros((0, 3), int)
    peaks &= v >= ndi.maximum_filter(smooth, 3, mode="nearest")[inner]
    at = np.argwhere(peaks)
    at = at[np.argsort(-v[tuple(at.T)], kind="stable")] + (rz, rxy, rxy)
    kept = np.empty((max_spots, 3), int)
    n = 0
    for p in at:
        if n == max_spots:
            break
        if not n or (np.abs(kept[:n] - p) > (rz, rxy, rxy)).any(1).all():
            kept[n] = p
            n += 1
    return kept[:n]


def spot_widths(block, spacing, ceiling=None) -> tuple[np.ndarray, np.ndarray]:
    """Spots of a block (n, 3) and their FWHM along z, y, x in um (n, 3; nan where
    the fit failed); saturated spots are left out (measureSpots)."""
    radius = profile_radius(spacing)
    rz, rxy = radius
    at, out = [], []
    for z, y, x in find_spots(block, radius):
        if ceiling is not None and block[z, y, x] >= ceiling:
            continue
        w = []
        for r, sp, prof in (
            (rz, spacing[0], block[z - rz : z + rz + 1, y, x]),
            (rxy, spacing[1], block[z, y - rxy : y + rxy + 1, x]),
            (rxy, spacing[2], block[z, y, x - rxy : x + rxy + 1]),
        ):
            sigma = fit_gaussian1d(prof, r)
            w.append(np.nan if sigma is None else sigma * FWHM_PER_SIGMA * sp)
        at.append((z, y, x))
        out.append(w)
    return np.array(at, int).reshape(-1, 3), np.array(out, float).reshape(-1, 3)


# ---------------------------------------------------------------------------
# shift between channels
# ---------------------------------------------------------------------------


def _detail(block, spacing, fine_um=2.0, coarse_um=12.0) -> np.ndarray:
    """Band-passed log image, tapered to 0 at the faces: small structures of
    either stain count, whatever their brightness; smooth background doesn't."""
    x = np.log1p(block.astype(np.float32))
    sp = np.asarray(spacing, float)
    x = ndi.gaussian_filter(x, fine_um / sp / 2) - ndi.gaussian_filter(
        x, coarse_um / sp
    )
    for ax, n in enumerate(x.shape):
        w = np.ones(n, np.float32)
        m = max(1, n // 8)
        w[:m] = np.sin(np.pi / 2 * (np.arange(m) + 0.5) / m) ** 2
        w[-m:] = w[:m][::-1]
        x *= w.reshape([-1 if a == ax else 1 for a in range(x.ndim)])
    return x - x.mean()


def _vertex(a, b, c) -> float:
    """Offset of a parabola's maximum from the middle of three samples."""
    d = a - 2 * b + c
    return 0.0 if d >= 0 else float(np.clip(0.5 * (a - c) / d, -0.5, 0.5))


def channel_shifts(ref, others, spacing, max_shift_um=(40.0, 30.0, 30.0)) -> list:
    """Displacement of each block of others from ref, the same tissue in another
    channel: a list of (shift um zyx, ncc, distinctness), or None if a block has
    no detail.

    The shift is the peak of the normalised cross-correlation of the band-passed
    log images, to a fraction of a voxel; adding it to a position in ref gives
    the position in the other channel. ncc is the peak's height; distinctness is
    its ratio to the next highest peak (more than 10 um away), so a match by
    chance has a low value of both. A peak at the edge of the search range has
    distinctness 1."""
    sp = np.asarray(spacing, float)
    a = _detail(ref, sp)
    na = float(np.sqrt((a**2).sum()))
    fa = np.conj(sfft.rfftn(a))
    r = [
        int(min(max(2, round(m / s)), (n - 1) // 2))
        for m, s, n in zip(max_shift_um, sp, a.shape)
    ]
    out = []
    for o in others:
        b = _detail(o, sp)
        nb = float(np.sqrt((b**2).sum()))
        if not (na > 0 and nb > 0):
            out.append(None)
            continue
        cc = sfft.irfftn(fa * sfft.rfftn(b), s=a.shape) / (na * nb)
        for ax, k in enumerate(r):  # shifts -k..k
            cc = np.take(cc, np.arange(-k, k + 1), axis=ax, mode="wrap")
        p = np.unravel_index(int(np.argmax(cc)), cc.shape)
        peak = float(cc[p])
        sub = []
        inside = all(0 < i < n - 1 for i, n in zip(p, cc.shape))
        for ax, i in enumerate(p):
            line = cc[tuple(slice(None) if a_ == ax else j for a_, j in enumerate(p))]
            sub.append(_vertex(*line[i - 1 : i + 2]) if inside else 0.0)
        shift = (np.array(p) - r + sub) * sp
        ratio = 1.0
        if inside and peak > 0:
            # other peaks, not the shoulders of a broad one
            grid = np.ogrid[tuple(slice(0, n) for n in cc.shape)]
            away = sum(
                ((g - i) / max(2.0, 10.0 / s)) ** 2 for g, i, s in zip(grid, p, sp)
            )
            rest = cc[(away > 1) & (cc >= ndi.maximum_filter(cc, 3, mode="nearest"))]
            second = float(rest.max()) if rest.size else 0.0
            ratio = peak / max(second, 0.05 * peak)
        out.append((shift, peak, ratio))
    return out


# ---------------------------------------------------------------------------
# stripes
# ---------------------------------------------------------------------------


# half-width of the wedge of directions that counts as along x: the sheets of a
# multi-angle illumination cross at small angles
_WEDGE_DEG = 15.0


def _wedges(n: int, spacing: float, lo_um: float, hi_um: float) -> list:
    """Masks of the 2-D spectrum of an n x n image: wavelengths lo_um to hi_um,
    split into 6 wedges of directions; the first holds stripes along x."""
    k = np.fft.fftfreq(n, spacing)
    ky, kx = np.meshgrid(k, k, indexing="ij")
    f = np.hypot(ky, kx)
    band = (f >= 1 / hi_um) & (f <= 1 / lo_um)
    angle = np.degrees(np.arctan2(kx, ky))  # 0: varies along y only
    which = np.floor((angle + _WEDGE_DEG) / (2 * _WEDGE_DEG)).astype(int) % 6
    return [band & (which == w) for w in range(6)]


def stripes(image, spacing: float, band_um=(6.5, 80.0)) -> tuple[float, float]:
    """(stripe variance, detail variance) of a square image (y, x) with pixels of
    spacing um, both relative to the local intensity.

    The image is divided by its local mean, very bright and dark pixels are
    limited (single objects), and its spectrum is split by direction. Stripe
    variance: what the directions within 15 degrees of stripes along x have more
    than the median of the other directions, for wavelengths in band_um. Texture
    and noise have no preferred direction, so they cancel on average; single
    images scatter around 0 (also below it), so average before taking the root.
    Structures along x (fibres, vessels, layers) count as stripes.

    Detail variance: the median over the other directions, for wavelengths of 4
    to 12 pixels, times the number of directions. Removing stripes leaves it as
    it is; smoothing across the stripes, which also lowers the stripe variance,
    lowers it too. (SPIMquant's sharpness hardly notices smoothing along one
    axis: it is the ratio of two bands that both get weaker.)"""
    n = min(image.shape)
    x = image[:n, :n].astype(np.float32)
    x = x / np.maximum(ndi.gaussian_filter(x, 25.0 / spacing), 1e-6)
    mid = np.median(x)
    lim = 4 * 1.4826 * float(np.median(np.abs(x - mid)))
    x = np.clip(x, mid - lim, mid + lim)
    w = np.hanning(n + 2)[1:-1].astype(np.float32)
    w = w[:, None] * w[None, :]
    x = (x - (x * w).sum() / w.sum()) * w
    power = np.abs(sfft.fft2(x)) ** 2 / (n * n * float((w**2).sum()))
    p = [float(power[m].sum()) for m in _wedges(n, spacing, *band_um)]
    fine = _wedges(n, spacing, 4 * spacing, 12 * spacing)[1:]
    d = [float(power[m].sum()) for m in fine]
    return p[0] - float(np.median(p[1:])), 6 * float(np.median(d))
