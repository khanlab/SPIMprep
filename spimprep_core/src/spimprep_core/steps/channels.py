"""Registration channel selection: score each channel on the tile overlaps.

For overlapping face neighbours (stage positions) at a few z positions, the
overlap is read from both tiles for all channels (downsampled in y/x). Per
channel and pair: tissue fraction (above the channel's log-Otsu threshold in
both tiles) and the best normalised cross-correlation of the smoothed log images
over a small shift search. Score = median NCC x fraction of pairs with enough
tissue. The best channel is selected unless the selection is overridden.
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

CHANNEL_JSON = "qc/channelscores.json"

_W: dict = {}


def _init(path, thr, ds, max_shift_px, min_tissue_frac):
    _W.update(
        path=path,
        thr=thr,
        ds=ds,
        max_shift_px=max_shift_px,
        min_tissue_frac=min_tissue_frac,
        arr=None,
    )


def _score(p, z, i, j, si, sj, ext):
    from scipy import ndimage as ndi

    if _W["arr"] is None:
        _W["arr"] = _W["path"].open()
    a, ds = _W["arr"], _W["ds"]
    A = a[i, :, z, si[0] : si[0] + ext[0] : ds, si[1] : si[1] + ext[1] : ds].astype(
        np.float32
    )
    B = a[j, :, z, sj[0] : sj[0] + ext[0] : ds, sj[1] : sj[1] + ext[1] : ds].astype(
        np.float32
    )
    out = []
    for c in range(A.shape[0]):
        thr = _W["thr"][c]
        sa, sb = ndi.gaussian_filter(A[c], 1.5), ndi.gaussian_filter(B[c], 1.5)
        frac = float(((sa > thr) & (sb > thr)).mean())
        ncc = np.nan
        if frac >= _W["min_tissue_frac"]:
            ncc = inorm.best_shift_ncc(
                np.log1p(np.maximum(sa, 0)),
                np.log1p(np.maximum(sb, 0)),
                _W["max_shift_px"] // ds,
            )[0]
        out.append((frac, ncc))
    return p, z, out


def select_channel(selection, layout: TileLayout, scores: dict | None) -> int:
    if selection in (None, "", "auto"):
        if scores is None:
            return 0
        return int(scores["auto_index"])
    return layout.channel_index(selection)


def scoring_plan(layout: TileLayout, cfg: dict, shape) -> dict:
    """What channel scoring reads, from the layout alone: the overlapping face
    neighbours, the sampled z positions, the (tile, z) planes of the threshold
    sample (read at [::8, ::8]) and the scoring tasks (each reads plane z of
    tiles i and j). planes(): every (tile, z) plane any of them reads."""
    opts = dict(cfg.get("overlap_scoring") or {})
    n_z = int(opts.get("n_z", 6))
    n_tiles, n_ch, nz, ny, nx = (int(n) for n in shape)
    spacing = layout.spacing()
    origins = layout.origins()
    eye = [np.eye(4)] * n_tiles
    boxes = inorm.tile_world_boxes(origins, spacing, (nz, ny, nx), eye)
    overlaps = inorm.face_neighbours(
        inorm.pairwise_overlaps(boxes, np.array([0, 16, 16]) * spacing),
        spacing,
        (ny, nx),
    )
    z_samples = np.linspace(0.2 * nz, 0.8 * nz, n_z).astype(int)

    rng = np.random.default_rng(0)
    thr_planes = [
        (int(t), int(z))
        for t, z in zip(rng.integers(0, n_tiles, 48), rng.integers(0, nz, 48))
    ]

    tasks = []
    for p, (i, j, (lo, hi)) in enumerate(overlaps):
        si, ei = inorm.world_box_to_index_box(
            lo, hi, origins[i], spacing, eye[i], (nz, ny, nx)
        )
        sj, ej = inorm.world_box_to_index_box(
            lo, hi, origins[j], spacing, eye[j], (nz, ny, nx)
        )
        ext = np.minimum(ei - si, ej - sj)
        if np.any(ext[1:] < 16):
            continue
        for z in z_samples:
            tasks.append(
                (
                    p,
                    int(z),
                    i,
                    j,
                    tuple(int(v) for v in si[1:]),
                    tuple(int(v) for v in sj[1:]),
                    tuple(int(v) for v in ext[1:]),
                )
            )
    return dict(
        overlaps=overlaps, z_samples=z_samples, thr_planes=thr_planes, tasks=tasks
    )


def scoring_planes(plan: dict) -> set:
    """Every (tile, z) plane channel scoring reads (all channels of each)."""
    planes = set(plan["thr_planes"])
    for _, z, i, j, *_ in plan["tasks"]:
        planes.update({(int(i), z), (int(j), z)})
    return planes


def score_channels(
    zarr_path, layout: TileLayout, cfg: dict, out_json=None, workers=None
) -> dict:
    """Score every channel on the tile overlaps (see the module docstring);
    zarr_path: the tiles (a TileSource or a zarr path). workers: process pool
    size (default n_workers(cfg); 1 runs in this process)."""
    opts = dict(cfg.get("overlap_scoring") or {})
    ds = int(opts.get("downsample", 4))
    max_shift_px = int(opts.get("max_shift_px", 32))
    min_tissue_frac = float(opts.get("min_tissue_fraction", 0.2))
    stains = list(layout.channels)

    src = as_tile_source(zarr_path)
    arr = src.open()
    n_ch = int(arr.shape[1])
    plan = scoring_plan(layout, cfg, arr.shape)
    overlaps, z_samples, tasks = plan["overlaps"], plan["z_samples"], plan["tasks"]
    sample = np.stack([arr[t, :, z, ::8, ::8] for t, z in plan["thr_planes"]]).astype(
        np.float32
    )
    thr = [inorm.tissue_threshold(sample[:, c]) for c in range(n_ch)]

    t0 = time.time()
    results = parallel.run_tasks(
        _score,
        tasks,
        n_workers(cfg) if workers is None else workers,
        initializer=_init,
        initargs=(src, thr, ds, max_shift_px, min_tissue_frac),
        label="channel scoring",
        unit="samples",
        stage="channel scoring",
        n_reports=4,
    )
    log.info("scored %d overlap samples in %.0fs", len(tasks), time.time() - t0)

    per_channel = {}
    for c in range(n_ch):
        fr = np.array([o[c][0] for _, _, o in results])
        nc = np.array([o[c][1] for _, _, o in results])
        usable = np.isfinite(nc)
        med_ncc = float(np.median(nc[usable])) if usable.any() else 0.0
        coverage = float(usable.mean()) if len(nc) else 0.0
        per_channel[stains[c]] = {
            "index": c,
            "otsu_threshold": thr[c],
            "median_tissue_fraction": float(np.median(fr)) if len(fr) else 0.0,
            "coverage": coverage,
            "median_ncc": med_ncc,
            "score": med_ncc * coverage,
        }
    auto_idx = max(per_channel.values(), key=lambda v: v["score"])["index"]
    selection = cfg.get("registration_channel", "auto")
    out = {"auto_index": int(auto_idx)}
    sel_idx = select_channel(selection, layout, out)
    out = {
        "selection": "auto" if selection in (None, "", "auto") else "override",
        "selected_index": int(sel_idx),
        "selected_name": stains[sel_idx],
        "auto_index": int(auto_idx),
        "channels": per_channel,
        "n_pairs": len(overlaps),
        "z_samples": [int(z) for z in z_samples],
        "pairs": [
            {
                "tile_a": int(layout.tiles[overlaps[p][0]].index),
                "tile_b": int(layout.tiles[overlaps[p][1]].index),
                "z": z,
                "tissue_fraction": [o[0] for o in res],
                "ncc": [None if not np.isfinite(o[1]) else o[1] for o in res],
            }
            for p, z, res in results
        ],
    }
    log.info(
        "registration channel: %s (%d, %s); scores %s",
        out["selected_name"],
        sel_idx,
        out["selection"],
        {k: round(v["score"], 3) for k, v in per_channel.items()},
    )
    if out_json:
        Path(out_json).parent.mkdir(parents=True, exist_ok=True)
        Path(out_json).write_text(json.dumps(out, indent=1))
    return out
