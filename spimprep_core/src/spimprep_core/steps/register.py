"""Registration: channel selection, background tile exclusion, tile affines via
the stitching backend, then per-tile intensity gains."""

from __future__ import annotations

import json
import logging
from pathlib import Path

import numpy as np

from .. import events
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


def tiles_with_sample(darr, channel: int, details: dict | None = None) -> list:
    n_z = darr.shape[2]
    z_step = max(1, n_z // 64)
    import dask

    with dask.config.set(scheduler="threads"):
        means = darr[:, channel, ::z_step].mean(axis=(1, 2, 3)).compute()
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


def tileset(work, cfg, layout: TileLayout, gains_npz=None) -> TileSet:
    from ..stitching import gain_scaler

    src = tile_source(work, cfg)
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


def register(work, cfg: dict) -> dict:
    work = Path(work)
    layout = TileLayout.load(work)
    src = tile_source(work, cfg)
    log.info("registering %s", src.describe())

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
        include = tiles_with_sample(tiles.data, reg_channel, background)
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
    result = backend.register(tiles, reg_channel, include, rcfg)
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
