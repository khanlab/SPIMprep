"""Per-tile intensity gains from registered tile overlaps.

For each overlapping face-neighbour pair and z bin, the overlap is read from
both tiles (every z_step-th plane, downsampled in y/x; all samples of a tile and
z bin in one read, so each chunk is decoded once), smoothed and masked to
tissue, and the median log ratio is taken per channel. Log gains are solved by
robust least squares over all pairs (see normalize.py), per tile and channel
(mode "tile") or also per z bin (mode "tile_z"). Applied lazily during fusion:
tile <- tile * exp(-log_gain).
"""

from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np

from .. import normalize as inorm
from .. import parallel
from ..config import n_workers
from ..layout import TileLayout
from ..tiles import as_tile_source

log = logging.getLogger("spimprep")

GAINS_NPZ = "tilegains.npz"
GAINS_QC_JSON = "qc/tilegains.json"

_W: dict = {}


def _init(path, mask_ch, thr, sigma):
    _W.update(path=path, mask_ch=mask_ch, thr=thr, sigma=sigma, arr=None)


def _read_group(keys):
    """The overlap samples of one tile and z bin (keys as TileArray indices),
    reading each chunk once (a tile's x overlaps with both neighbours span
    nearly all of its chunks)."""
    if _W["arr"] is None:
        _W["arr"] = _W["path"].open()
    return _W["arr"].read_many(keys)


def _measure(p, b, A, B):
    n = min(A.shape[1], B.shape[1])
    out = inorm.overlap_log_ratios(
        A[:, :n], B[:, :n], _W["mask_ch"], _W["thr"], sigma=_W["sigma"]
    )
    return p, b, out


def _sample_keys(tasks, z_step, ds):
    """Group the overlap sample reads by tile and z bin.

    tasks: (p, b, i, j, za0, za1, dz, (ya, xa), (yb, xb), (ey, ex)), as built in
    estimate_gains. Returns (groups, where): groups holds one list of
    TileArray keys per (tile, z bin b of the pair), and where[k] is
    ((group, index) of A, (group, index) of B) for task k. The keys are those
    of the per-pair reads, so the samples (and the gains) are unchanged.
    Grouping by the pair's bin rather than by the first plane read keeps a
    neighbour's read, shifted by dz to a few planes before the bin edge, out
    of the previous bin's group (which would decode those chunks twice)."""
    gid: dict = {}
    groups: list = []
    where = []
    for p, b, i, j, za0, za1, dz, (ya, xa), (yb, xb), (ey, ex) in tasks:
        loc = []
        for t, z0, z1, y0, x0 in (
            (i, za0, za1, ya, xa),
            (j, za0 + dz, za1 + dz, yb, xb),
        ):
            key = (
                t,
                slice(None),
                slice(z0, z1, z_step),
                slice(y0, y0 + ey, ds),
                slice(x0, x0 + ex, ds),
            )
            g = gid.setdefault((t, b), len(gid))
            if g == len(groups):
                groups.append([])
            groups[g].append(key)
            loc.append((g, len(groups[g]) - 1))
        where.append(tuple(loc))
    return groups, where


def estimate_gains(
    zarr_path,
    layout: TileLayout,
    affines: np.ndarray,
    cfg: dict,
    selected_channel: int = 0,
    out_npz=None,
    out_qc=None,
) -> dict:
    """affines: (n_tiles, 4, 4) registration affines (world, zyx)."""
    opts = dict(cfg.get("intensity_normalization") or {})
    mode = opts.get("mode", "tile")
    z_step = int(opts.get("z_step", 8))
    ds = int(opts.get("downsample", 4))
    sigma = float(opts.get("sigma", 2.0))
    min_overlap_px = int(opts.get("min_overlap_px", 16))
    max_abs_log_gain = float(opts.get("max_abs_log_gain", 0.7))
    z_smooth_bins = float(opts.get("z_smooth_bins", 1.0))
    ridge = float(opts.get("ridge", 0.05))

    src = as_tile_source(zarr_path)
    arr = src.open()
    n_tiles, n_ch, n_z, n_y, n_x = arr.shape
    # z bins: at least z_bin planes, a multiple of the zarr z chunk
    zc = int(arr.chunks[2])
    zc = zc * max(1, -(-int(opts.get("z_bin", 256)) // zc))
    spacing = layout.spacing()
    origins = layout.origins()
    affines = [np.asarray(a) for a in affines]

    boxes = inorm.tile_world_boxes(origins, spacing, (n_z, n_y, n_x), affines)
    min_size = np.array([zc, min_overlap_px, min_overlap_px]) * spacing
    overlaps = inorm.pairwise_overlaps(boxes, min_size * np.array([0, 1, 1]))
    overlaps = inorm.face_neighbours(overlaps, spacing, (n_y, n_x))
    log.info("%d tiles, %d overlapping pairs", n_tiles, len(overlaps))

    rng = np.random.default_rng(0)
    sample = np.stack(
        [
            arr[int(t), :, int(z), ::8, ::8]
            for t, z in zip(rng.integers(0, n_tiles, 64), rng.integers(0, n_z, 64))
        ]
    ).astype(np.float32)
    if opts.get("mask", "union") == "selected":
        mask_ch = int(selected_channel)
        thr = inorm.tissue_threshold(sample[:, mask_ch])
    else:
        mask_ch = "union"
        thr = [inorm.tissue_threshold(sample[:, c]) for c in range(n_ch)]

    z_bins = list(range(0, n_z, zc))
    tasks = []
    for p, (i, j, (lo, hi)) in enumerate(overlaps):
        si, ei = inorm.world_box_to_index_box(
            lo, hi, origins[i], spacing, affines[i], (n_z, n_y, n_x)
        )
        sj, ej = inorm.world_box_to_index_box(
            lo, hi, origins[j], spacing, affines[j], (n_z, n_y, n_x)
        )
        ext = np.minimum(ei - si, ej - sj)
        if np.any(ext[1:] < min_overlap_px):
            continue
        for b, z0 in enumerate(z_bins):
            za0, za1 = max(si[0], z0), min(si[0] + ext[0], z0 + zc)
            if za1 - za0 < z_step:
                continue
            tasks.append(
                (
                    p,
                    b,
                    i,
                    j,
                    int(za0),
                    int(za1),
                    int(sj[0] - si[0]),
                    tuple(int(v) for v in si[1:]),
                    tuple(int(v) for v in sj[1:]),
                    tuple(int(v) for v in ext[1:]),
                )
            )
    t0 = time.time()
    groups, where = _sample_keys(tasks, z_step, ds)
    samples = parallel.run_tasks(
        _read_group,
        [(g,) for g in groups],
        n_workers(cfg),
        initializer=_init,
        initargs=(src, mask_ch, thr, sigma),
        label="tile gains: read",
        unit="tile z bins",
        stage="tile gains: read",
        n_reports=4,
    )
    t1 = time.time()
    results = parallel.run_tasks(
        _measure,
        [
            (t[0], t[1], samples[ga][ka], samples[gb][kb])
            for t, ((ga, ka), (gb, kb)) in zip(tasks, where)
        ],
        n_workers(cfg),
        initializer=_init,
        initargs=(src, mask_ch, thr, sigma),
        label="tile gains",
        unit="samples",
        stage="tile gains",
        n_reports=4,
    )
    del samples
    log.info(
        "measured %d overlap samples in %.0fs (read %d tile z bins in %.0fs)",
        len(tasks),
        time.time() - t0,
        len(groups),
        t1 - t0,
    )

    n_pairs, n_bins = len(overlaps), len(z_bins)
    R = np.full((n_ch, n_pairs, n_bins), np.nan)
    W = np.zeros((n_ch, n_pairs, n_bins))
    for p, b, out in results:
        for c, (lr, npx) in enumerate(out):
            R[c, p, b], W[c, p, b] = lr, npx
    pairs = [(i, j) for i, j, _ in overlaps]
    tile_ids = [t.index for t in layout.tiles]

    log_gains = np.zeros((n_tiles, n_ch, n_bins))
    qc = {
        "mode": mode,
        "mask": str(mask_ch),
        "n_pairs": n_pairs,
        "n_z_bins": n_bins,
        "channels": {},
        "tiles": tile_ids,
        "pairs": [[tile_ids[i], tile_ids[j]] for i, j in pairs],
    }
    ia = np.array([i for i, _ in pairs], int)
    ja = np.array([j for _, j in pairs], int)
    for c in range(n_ch):
        wsum = W[c].sum(1)
        r_all = np.where(
            wsum > 0, np.nansum(R[c] * W[c], 1) / np.maximum(wsum, 1), np.nan
        )
        g_tile, _, w_robust = inorm.solve_gains_robust(
            n_tiles, pairs, r_all, np.sqrt(wsum), ridge=ridge
        )
        if mode == "tile_z":
            delta = np.zeros((n_tiles, n_bins))
            valid = np.zeros((n_tiles, n_bins), bool)
            for b in range(n_bins):
                rb = R[c, :, b] - (g_tile[ia] - g_tile[ja])
                d_b, _ = inorm.solve_gains(
                    n_tiles, pairs, rb, np.sqrt(W[c, :, b]), ridge=ridge
                )
                meas = np.isfinite(rb)
                for k in set(ia[meas]) | set(ja[meas]):
                    delta[k, b], valid[k, b] = d_b[k], True
            d_s = inorm.smooth_along_axis(delta, valid, z_smooth_bins)
            log_gains[:, c, :] = g_tile[:, None] + np.nan_to_num(d_s)
        else:
            log_gains[:, c, :] = g_tile[:, None]
        log_gains[:, c, :] = np.clip(
            log_gains[:, c, :], -max_abs_log_gain, max_abs_log_gain
        )
        corr = R[c] - (log_gains[ia, c, :] - log_gains[ja, c, :]) if n_pairs else R[c]
        ok = np.isfinite(R[c])

        def stat(f, x):
            return float(f(np.abs(x[ok]))) if ok.any() else None

        qc["channels"][layout.channels[c]] = {
            "n_measurements": int(ok.sum()),
            "median_abs_log_ratio_before": stat(np.median, R[c]),
            "median_abs_log_ratio_after": stat(np.median, corr),
            "p90_abs_log_ratio_before": stat(lambda v: np.percentile(v, 90), R[c]),
            "p90_abs_log_ratio_after": stat(lambda v: np.percentile(v, 90), corr),
            "gain_range": [
                float(np.exp(log_gains[:, c].min())),
                float(np.exp(log_gains[:, c].max())),
            ],
            "tile_gain": [float(v) for v in np.exp(log_gains[:, c].mean(1))],
            "pair_log_ratio_before": [
                None if not np.isfinite(v) else float(v) for v in r_all
            ],
            "pair_log_ratio_after": [
                None if not np.isfinite(v) else float(v - (g_tile[i] - g_tile[j]))
                for v, (i, j) in zip(r_all, pairs)
            ],
            "pair_robust_weight": [float(v) for v in w_robust],
        }
        ch = qc["channels"][layout.channels[c]]
        log.info(
            "gains %s: mismatch %s -> %s, range %.3f-%.3f",
            layout.channels[c],
            ch["median_abs_log_ratio_before"],
            ch["median_abs_log_ratio_after"],
            *ch["gain_range"],
        )

    if out_npz:
        np.savez(
            out_npz,
            log_gains=log_gains,
            tiles=np.array(tile_ids),
            z_bin_starts=np.array(z_bins),
            z_bin_size=zc,
            mode=mode,
        )
    if out_qc:
        Path(out_qc).parent.mkdir(parents=True, exist_ok=True)
        Path(out_qc).write_text(json.dumps(qc, indent=1))
    return {"log_gains": log_gains, "qc": qc}
