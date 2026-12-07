"""Per-tile intensity equalisation from registered tile overlaps.

Neighbouring tiles image the same tissue in their overlap, so the ratio of their
intensities there measures an acquisition difference between the tiles (e.g.
light-sheet illumination that varies across the mosaic). One gain per tile (and
channel, optionally per z range) is found by a global least-squares solve over all
overlapping pairs, in the same way as groupwise registration resolves pairwise
transforms over the view adjacency graph:

    pairwise:  r_ij = median over tissue pixels of log(I_i / I_j) in the overlap
    groupwise: minimise sum_ij w_ij (g_i - g_j - r_ij)^2, with mean(g) = 0
    apply:     I_i <- I_i * exp(-g_i)

No Snakemake dependency (used by workflow/scripts/estimate_tile_gains.py and the
fusion script); written to be portable to multiview-stitcher.

Tile geometry: tile i has metadata origin o_i (world, zyx), spacing s (zyx) and a
registration affine A_i (4x4, zyx, world -> world); a pixel index p maps to world
A_i @ (o_i + s * p).
"""

from __future__ import annotations

import itertools

import numpy as np

# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------


def _homog(points):
    return np.concatenate([points, np.ones((len(points), 1))], axis=1)


def tile_world_boxes(origins, spacing, shape, affines):
    """Axis-aligned world bounding boxes (min, max), zyx, of each tile."""
    spacing = np.asarray(spacing, float)
    corners = np.array(list(itertools.product(*[(0, n) for n in shape])), float)
    boxes = []
    for o, A in zip(origins, affines):
        w = (_homog(np.asarray(o) + corners * spacing) @ np.asarray(A).T)[:, :3]
        boxes.append((w.min(0), w.max(0)))
    return boxes


def pairwise_overlaps(boxes, min_size):
    """Pairs (i, j, (lo, hi)) whose boxes overlap by at least min_size (zyx, world)."""
    out = []
    for i, j in itertools.combinations(range(len(boxes)), 2):
        lo = np.maximum(boxes[i][0], boxes[j][0])
        hi = np.minimum(boxes[i][1], boxes[j][1])
        if np.all(hi - lo >= np.asarray(min_size)):
            out.append((i, j, (lo, hi)))
    return out


def face_neighbours(overlaps, spacing, shape_yx, min_frac=0.5):
    """Keep overlaps of face neighbours: thin across the seam and long along it
    (at least min_frac of the tile in the other in-plane axis). Corner overlaps of
    diagonal neighbours are thin in both and are dropped."""
    spacing = np.asarray(spacing, float)
    ny, nx = shape_yx
    out = []
    for i, j, (lo, hi) in overlaps:
        ey, ex = (np.asarray(hi) - np.asarray(lo))[1:] / spacing[1:]
        fy, fx = ey / ny, ex / nx
        if min(fy, fx) < min_frac <= max(fy, fx):
            out.append((i, j, (lo, hi)))
    return out


def world_box_to_index_box(lo, hi, origin, spacing, affine, shape):
    """Index-space box (start, stop) per axis of a world box in a tile.

    Assumes the registration affine is close to a translation (true for stage
    tiling); the box is mapped through the full inverse affine and rounded.
    """
    Ainv = np.linalg.inv(np.asarray(affine))
    corners = np.array(list(itertools.product(*zip(lo, hi))), float)
    p = ((_homog(corners) @ Ainv.T)[:, :3] - np.asarray(origin)) / np.asarray(spacing)
    start = np.clip(np.floor(p.min(0)).astype(int), 0, shape)
    stop = np.clip(np.ceil(p.max(0)).astype(int), 0, shape)
    return start, stop


# ---------------------------------------------------------------------------
# pairwise measurement
# ---------------------------------------------------------------------------


def overlap_log_ratio(a, b, thr, sigma=2.0, min_px=200, margin=2):
    """Median log(a/b) over pixels that are tissue (> thr after smoothing) in both.

    a, b: arrays of the same shape (z, y, x) covering the same world region.
    Returns (log_ratio, n_pixels) or (nan, n) if too few tissue pixels.
    """
    from scipy import ndimage as ndi

    a = ndi.gaussian_filter(a.astype(np.float32), (0, sigma, sigma))
    b = ndi.gaussian_filter(b.astype(np.float32), (0, sigma, sigma))
    m = (a > thr) & (b > thr)
    if margin:
        m[:, :margin] = m[:, -margin:] = False
        m[:, :, :margin] = m[:, :, -margin:] = False
    n = int(m.sum())
    if n < min_px:
        return np.nan, n
    return float(np.median(np.log(a[m] / b[m]))), n


def overlap_log_ratios(a, b, mask_channel, thr, sigma=2.0, min_px=200, margin=2):
    """Per-channel median log(a/b) over the same tissue pixels for all channels.

    mask_channel: a channel index (tissue = that channel above thr) or "union"
    (tissue = any channel above its own threshold; thr is then a list).
    """
    return _overlap_log_ratios(a, b, mask_channel, thr, sigma, min_px, margin)


def _overlap_log_ratios(a, b, mask_channel, thr, sigma=2.0, min_px=200, margin=2):
    """Per-channel median log(a/b) over the same tissue pixels for all channels.

    a, b: (c, z, y, x) arrays covering the same world region. Tissue = smoothed
    mask_channel above thr in both tiles (tissue vs background does not depend on
    the stain; per-channel thresholds drop most overlaps for sparse stains).
    Returns a list of (log_ratio, n_pixels) per channel.
    """
    from scipy import ndimage as ndi

    sm = lambda x: ndi.gaussian_filter(x.astype(np.float32), (0, sigma, sigma))
    smoothed_a = [sm(a[c]) for c in range(a.shape[0])]
    smoothed_b = [sm(b[c]) for c in range(b.shape[0])]
    if mask_channel == "union":
        m = np.zeros(smoothed_a[0].shape, bool)
        for c in range(a.shape[0]):
            m |= (smoothed_a[c] > thr[c]) & (smoothed_b[c] > thr[c])
    else:
        m = (smoothed_a[mask_channel] > thr) & (smoothed_b[mask_channel] > thr)
    if margin:
        m[:, :margin] = m[:, -margin:] = False
        m[:, :, :margin] = m[:, :, -margin:] = False
    out = []
    for c in range(a.shape[0]):
        ac, bc = smoothed_a[c], smoothed_b[c]
        mc = m & (ac > 0) & (bc > 0)
        n = int(mc.sum())
        out.append(
            (float(np.median(np.log(ac[mc] / bc[mc]))) if n >= min_px else np.nan, n)
        )
    return out


# ---------------------------------------------------------------------------
# groupwise resolution
# ---------------------------------------------------------------------------


def solve_gains(n_views, pairs, log_ratios, weights=None, ridge=0.0):
    """Least-squares log gains g (mean 0) with g_i - g_j ~ r_ij.

    ridge: weight (relative to the median pair weight) of a pull of every gain
    towards 0, so views constrained by few overlaps are not over-corrected.

    pairs: list of (i, j); log_ratios: r_ij (nan entries ignored); weights: w_ij.
    Views not connected to any measured pair get gain 0 (no correction); each
    connected component is centred separately.
    Returns (g, residuals) with residuals aligned to pairs (nan where unmeasured).
    """
    r = np.asarray(log_ratios, float)
    w = np.ones_like(r) if weights is None else np.asarray(weights, float)
    ok = np.isfinite(r) & (w > 0)
    g = np.zeros(n_views)
    res = np.full(len(r), np.nan)
    if not ok.any():
        return g, res
    # connected components of the measured graph
    parent = list(range(n_views))

    def find(k):
        while parent[k] != k:
            parent[k] = parent[parent[k]]
            k = parent[k]
        return k

    for (i, j), good in zip(pairs, ok):
        if good:
            parent[find(i)] = find(j)
    comps = {}
    for v in range(n_views):
        comps.setdefault(find(v), []).append(v)
    for members in comps.values():
        if len(members) < 2:
            continue
        idx = {v: k for k, v in enumerate(members)}
        rows = [
            (k, i, j)
            for k, ((i, j), good) in enumerate(zip(pairs, ok))
            if good and i in idx
        ]
        nm = len(members)
        n_ridge = nm if ridge > 0 else 0
        A = np.zeros((len(rows) + 1 + n_ridge, nm))
        b = np.zeros(len(rows) + 1 + n_ridge)
        sw = np.ones(len(rows) + 1 + n_ridge)
        for q, (k, i, j) in enumerate(rows):
            A[q, idx[i]], A[q, idx[j]] = 1.0, -1.0
            b[q] = r[k]
            sw[q] = np.sqrt(w[k])
        q0 = len(rows)
        A[q0, :] = 1.0  # gauge: mean gain 0 within the component
        sw[q0] = np.sqrt(np.median(w[ok]))
        if n_ridge:
            lam = ridge * np.median(w[ok])
            for v in range(nm):
                A[q0 + 1 + v, v] = 1.0
                sw[q0 + 1 + v] = np.sqrt(lam)
        sol = np.linalg.lstsq(A * sw[:, None], b * sw, rcond=None)[0]
        for v, k in idx.items():
            g[v] = sol[k]
    for k, ((i, j), good) in enumerate(zip(pairs, ok)):
        if good:
            res[k] = r[k] - (g[i] - g[j])
    return g, res


def solve_gains_robust(
    n_views, pairs, log_ratios, weights=None, ridge=0.0, n_iter=5, k=1.345
):
    """solve_gains with iteratively reweighted least squares (Huber weights,
    scale from the median absolute residual), so overlaps that disagree with the
    rest (misregistration, little tissue, edge effects) count less."""
    w0 = np.ones(len(log_ratios)) if weights is None else np.asarray(weights, float)
    w = w0.copy()
    g, res = solve_gains(n_views, pairs, log_ratios, w, ridge=ridge)
    for _ in range(n_iter):
        ok = np.isfinite(res)
        if ok.sum() < 3:
            break
        scale = 1.4826 * np.median(np.abs(res[ok])) + 1e-6
        u = np.abs(np.nan_to_num(res)) / (k * scale)
        w = w0 * np.where(u <= 1, 1.0, 1.0 / np.maximum(u, 1e-12))
        g, res = solve_gains(n_views, pairs, log_ratios, w, ridge=ridge)
    return g, res, w


def tissue_threshold(sample):
    """Tissue / background threshold: Otsu on log intensities. Linear Otsu splits
    bright structures (e.g. vessels) from everything else: on AS70F5 CD31 it kept
    3% of pixels, log Otsu 66% (the tissue)."""
    from skimage.filters import threshold_otsu

    s = np.asarray(sample, np.float32)
    return float(np.expm1(threshold_otsu(np.log1p(np.maximum(s, 0)))))


# ---------------------------------------------------------------------------
# overlap scoring (channel selection)
# ---------------------------------------------------------------------------


def best_shift_ncc(a, b, max_shift):
    """Max normalised cross-correlation between 2D images a and b over integer
    shifts up to max_shift (pixels) in each axis; returns (ncc, dy, dx)."""
    best = (-1.0, 0, 0)
    ny, nx = a.shape
    for dy in range(-max_shift, max_shift + 1):
        for dx in range(-max_shift, max_shift + 1):
            sa = a[max(0, dy) : ny + min(0, dy), max(0, dx) : nx + min(0, dx)]
            sb = b[max(0, -dy) : ny + min(0, -dy), max(0, -dx) : nx + min(0, -dx)]
            if sa.size < 64:
                continue
            p, q = sa - sa.mean(), sb - sb.mean()
            den = np.sqrt((p * p).sum() * (q * q).sum())
            if den > 0:
                v = float((p * q).sum() / den)
                if v > best[0]:
                    best = (v, dy, dx)
    return best


def smooth_along_axis(values, valid, sigma):
    """Gaussian smoothing of values (n_views, n_bins) along bins, ignoring
    invalid entries (normalised convolution)."""
    from scipy import ndimage as ndi

    v = np.where(valid, values, 0.0)
    wgt = valid.astype(float)
    num = ndi.gaussian_filter1d(v, sigma, axis=1, mode="nearest")
    den = ndi.gaussian_filter1d(wgt, sigma, axis=1, mode="nearest")
    out = np.where(den > 1e-3, num / np.maximum(den, 1e-12), np.nan)
    return out
