"""Registration: channel selection, background tile exclusion, tile affines via
the stitching backend, then per-tile intensity gains."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np

from .. import events, parallel, readstats
from ..config import n_workers
from ..layout import TileLayout
from ..stitching import TileSet, get_backend
from . import channels as channel_scoring
from . import gains as tile_gains
from .flatfield import tile_source

log = logging.getLogger("spimprep")

AFFINES_NPZ = "affines.npz"


def background_threshold(tile_means) -> float | None:
    """First valley of the histogram of per-tile means (None if no valley)."""
    from scipy.signal import find_peaks

    hist, edges = np.histogram(tile_means, bins=100)
    valleys, _ = find_peaks(-hist)
    return float(edges[valleys[0]]) if valleys.size else None


_W: dict = {}


def _init_sample(src):
    _W.update(src=src, arr=None)


def _sum_planes(arr, t: int, c: int, za: int, zb: int, z_step: int) -> tuple:
    x = arr[t, c, za:zb:z_step]
    return float(x.sum(dtype=np.float64)), int(x.size)


def _plane_sum(t: int, c: int, za: int, zb: int, z_step: int) -> tuple:
    """Sum and voxel count of planes za, za + z_step, ... < zb of tile t,
    channel c (flatfield applied)."""
    if _W["arr"] is None:
        _W["arr"] = _W["src"].open()
    return _sum_planes(_W["arr"], t, c, za, zb, z_step)


def _mean_tasks(arr, tiles, channel: int) -> list:
    """(t, c, za, zb, z_step) per tile and shard of planes, for every
    (n_z // 64)-th plane from plane 0."""
    n_z = int(arr.shape[2])
    z_step = max(1, n_z // 64)
    zs = int(arr.chunks[2])  # read chunks (shards) along z
    tasks = []
    for t in tiles:
        for z0 in range(0, n_z, zs):
            za = -(-z0 // z_step) * z_step  # first sampled plane in [z0, z0 + zs)
            if za < min(z0 + zs, n_z):
                tasks.append((t, channel, za, min(z0 + zs, n_z), z_step))
    return tasks


def tile_mean(arr, t: int, channel: int) -> float:
    """sampled_tile_means of one tile, read in this process (arr: an opened
    TileSource); the same value."""
    acc = np.zeros(2)
    for task in _mean_tasks(arr, [t], channel):
        acc += _sum_planes(arr, *task)
    return float(acc[0] / max(acc[1], 1))


def sampled_tile_means(src, channel: int, n_workers: int = 1) -> np.ndarray:
    """Mean of every (n_z // 64)-th plane of each tile (from plane 0), channel
    `channel`, flatfield applied. Reads only those planes (the zarr chunks that
    hold them), one task per tile and shard of planes."""
    arr = src.open()
    n_t = arr.shape[0]
    tasks = _mean_tasks(arr, range(n_t), channel)
    results = parallel.run_tasks(
        _plane_sum,
        tasks,
        n_workers,
        initializer=_init_sample,
        initargs=(src,),
        label="background check",
        n_reports=4,
    )
    acc = np.zeros((n_t, 2))
    for (t, *_), (s, n) in zip(tasks, results):
        acc[t] += (s, n)
    return acc[:, 0] / np.maximum(acc[:, 1], 1)


def tiles_with_sample(means, details: dict | None = None) -> list:
    """Tiles whose mean is above the background threshold (all tiles if the
    histogram of means has no valley)."""
    means = np.asarray(means, dtype=np.float64)
    thr = background_threshold(means)
    log.info("tile means %s, background threshold %s", np.round(means, 1).tolist(), thr)
    if details is not None:
        details.update(
            tile_means=[round(float(m), 2) for m in means], background_threshold=thr
        )
    if thr is None:
        return [True] * len(means)
    return [bool(m > thr) for m in means]


def save_affines(path, affines) -> None:
    np.savez(path, **{f"tile_{i}": np.asarray(a) for i, a in enumerate(affines)})


def load_affines(path, n_tiles: int) -> np.ndarray:
    z = np.load(path)
    return np.stack([z[f"tile_{i}"] for i in range(n_tiles)])


def tileset(work, cfg, layout: TileLayout, gains_npz=None, raw=None) -> TileSet:
    from ..stitching import gain_scaler

    src = tile_source(work, cfg, raw=raw)
    darr = src.dask()
    return TileSet(
        data=darr,
        origins=layout.origins(),
        spacing=layout.spacing(),
        channels=list(layout.channels),
        tile_scale=gain_scaler(gains_npz, int(darr.shape[2])) if gains_npz else None,
        source=src.path,
        correction=src.correction,
    )


def register(work, cfg: dict, pre=None) -> dict:
    """Channel scoring, background check, registration and tile gains.

    pre: results computed while the tiles were imported (steps.overlap.Overlap),
    used instead of computing them again: channel scores (``scores``), tile
    means of the background check (``tile_means``, by tile) and pairwise
    registrations (``pairwise``, see MultiviewStitcherBackend.register)."""
    work = Path(work)
    layout = TileLayout.load(work)
    src = tile_source(work, cfg)
    log.info("registering %s", src.describe())

    pre_scores = getattr(pre, "scores", None)
    if pre_scores is not None:
        scores = pre_scores
        out_json = work / channel_scoring.CHANNEL_JSON
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(json.dumps(scores, indent=1))
    else:
        with readstats.step("register: channel scoring"):
            scores = channel_scoring.score_channels(
                src, layout, cfg, out_json=work / channel_scoring.CHANNEL_JSON
            )
    reg_channel = int(scores["selected_index"])

    tiles = tileset(work, cfg, layout)
    rcfg = dict(cfg["registration"])
    # the histogram-valley heuristic is unreliable with few tiles (it always
    # drops the dimmest one), so only use it above a minimum tile count
    min_tiles = int(rcfg.get("exclude_background_min_tiles", 8))
    background = {}
    if rcfg.get("exclude_background_tiles", True) and tiles.n_tiles >= min_tiles:
        pre_means = getattr(pre, "tile_means", None) or {}
        if len(pre_means) == tiles.n_tiles:
            means = np.array([pre_means[t] for t in range(tiles.n_tiles)])
        else:
            with readstats.step("register: background check"):
                means = sampled_tile_means(src, reg_channel, n_workers(cfg))
        include = tiles_with_sample(means, background)
    else:
        include = [True] * tiles.n_tiles
    log.info(
        "registering %d/%d tiles on channel %s",
        sum(include),
        tiles.n_tiles,
        layout.channels[reg_channel],
    )
    backend = get_backend(rcfg.get("backend", "multiview-stitcher"))
    # one unit: the backend runs the pairwise registrations and the global
    # optimisation in one call
    events.progress(0, 1, "stage", stage="registration")
    with readstats.step("register: pairwise + global"):
        result = backend.register(
            tiles,
            reg_channel,
            include,
            rcfg,
            **(
                {"pairwise": pre.pairwise}
                if getattr(pre, "pairwise", None) is not None
                else {}
            ),
        )
    events.progress(1, 1, "stage", stage="registration")
    save_affines(work / AFFINES_NPZ, result.affines)
    for i, A in enumerate(result.affines):
        log.debug("tile %d translation %s", i, np.round(A[:3, 3], 2).tolist())
    info = dict(
        result.info,
        registration_channel=layout.channels[reg_channel],
        included=include,
        quality_threshold=float(rcfg.get("quality_threshold", 0.6)),
        **background,
    )
    (work / "qc").mkdir(exist_ok=True)
    (work / "qc" / "registration.json").write_text(
        json.dumps(
            dict(
                info,
                translations_um=[
                    np.round(A[:3, 3], 3).tolist() for A in result.affines
                ],
            ),
            indent=1,
        )
    )

    gains_npz = work / tile_gains.GAINS_NPZ
    if cfg["intensity_normalization"].get("enabled", True):
        with readstats.step("register: tile gains"):
            tile_gains.estimate_gains(
                src,
                layout,
                result.affines,
                cfg,
                selected_channel=reg_channel,
                out_npz=gains_npz,
                out_qc=work / tile_gains.GAINS_QC_JSON,
            )
    elif gains_npz.exists():
        gains_npz.unlink()
    return info
