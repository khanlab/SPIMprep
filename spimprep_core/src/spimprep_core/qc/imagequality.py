"""Image-quality measurements of the raw tiles -> WORK/qc/imagequality.json and
the "Image quality" section of the report. Reported only: no pass/flag.

- saturation: voxels at the camera's maximum, before any correction, counted
  over all voxels during the import (qc/import.json, per tile and channel).
- clipping: voxels the camera did not saturate but that the flatfield and tile
  gains push above 65535, estimated on z planes sampled in every tile.

Metrics that mind-spim-qc and SPIMquant also have use their definitions, except
that these are measured on the raw tiles, not on the fused image: their
saturated_fraction is the fraction of voxels at the top of the data type in a
crop of the fused image; here it is the fraction at import.saturation_value in
the source files, over every voxel of the tiles (overlaps count twice).
"""

from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np

from .. import parallel
from ..config import n_workers
from ..layout import TileLayout
from ..tiles import open_raw, raw_path

log = logging.getLogger("spimprep")

IMAGE_QUALITY_JSON = "qc/imagequality.json"
# raised when a measurement changes, so results of older versions are redone
VERSION = 1


def settings(cfg: dict) -> dict:
    return dict((cfg.get("qc") or {}).get("image_quality") or {})


def _sig(v, nd=4):
    """v to nd significant digits (None if missing or not finite)."""
    if v is None or not np.isfinite(v):
        return None
    return float(f"{float(v):.{nd}g}")


# ---------------------------------------------------------------------------
# saturation (from the import statistics)
# ---------------------------------------------------------------------------


def saturation(import_qc: dict | None, channel: int) -> dict | None:
    """One channel's saturation over all tiles; None if the import did not count
    it (work directories of older versions)."""
    tiles = (import_qc or {}).get("tiles") or []
    if not tiles or "saturated_fraction" not in tiles[0]:
        return None
    frac = np.array([t["saturated_fraction"][channel] for t in tiles], float)
    top = np.array([t["source_max"][channel] for t in tiles])
    n_top = np.array([t["source_max_voxels"][channel] for t in tiles])
    k = int(np.argmax(frac))
    return {
        "saturated_fraction": _sig(frac.mean()),  # tiles have equal sizes
        "saturation_value": import_qc.get("saturation_value"),
        "worst_tile": tiles[k]["index"] if frac[k] > 0 else None,
        "worst_tile_fraction": _sig(frac[k]),
        "n_tiles_saturated": int((frac > 0).sum()),
        # many voxels at a maximum below saturation_value: the camera
        # saturates lower than assumed
        "source_max": int(top.max()),
        "source_max_voxels": int(n_top[top == top.max()].sum()),
    }


# ---------------------------------------------------------------------------
# sampled planes
# ---------------------------------------------------------------------------

_W: dict = {}


def _init(raw, correction, scale, ceiling):
    _W.update(raw=raw, correction=correction, scale=scale, ceiling=ceiling, arr=None)


def _arr():
    if _W["arr"] is None:
        _W["arr"] = open_raw(_W["raw"])
    return _W["arr"]


def count_clipped(x, flat=None, dark=None, factors=None, ceiling=65535) -> int:
    """Voxels of x below ceiling (not saturated in the source) that tiles.correct
    clips at the top of the data type, in the flatfield or in the gains."""
    top = np.iinfo(x.dtype).max
    y = x.astype(np.float32)
    if dark is not None:
        y -= dark
    if flat is not None:
        y /= flat
    clipped = y > top
    if factors is not None:
        clipped |= np.rint(np.trunc(np.clip(y, 0, top)) * factors) > top
    return int(np.count_nonzero(clipped & (x < ceiling)))


def _plane(t: int, z: int) -> list:
    """Clipped voxels per channel of plane z of tile t."""
    x = _arr()[t, :, z]
    flats = darks = None
    if _W["correction"] is not None:
        flats, darks = _W["correction"].profiles()
    f = None
    if _W["scale"] is not None:
        f = np.asarray(_W["scale"](t), np.float32)  # (c, z|1, 1, 1)
        f = f[:, z if f.shape[1] > 1 else 0]
    return [
        count_clipped(
            x[c],
            None if flats is None else flats[c],
            None if darks is None else darks[c],
            None if f is None else f[c],
            _W["ceiling"],
        )
        for c in range(x.shape[0])
    ]


def sample_planes(n_tiles: int, nz: int, per_tile: int, seed: int = 0) -> list:
    """(tile, z): per_tile planes of every tile, one at random in each of
    per_tile equal ranges of z."""
    n = max(1, min(int(per_tile), nz))
    edges = np.linspace(0, nz, n + 1)
    u = np.random.default_rng(seed).random((n_tiles, n))
    z = np.minimum((edges[:-1] + u * np.diff(edges)).astype(int), nz - 1)
    return [(t, int(v)) for t in range(n_tiles) for v in z[t]]


# ---------------------------------------------------------------------------


def _correction(work: Path, cfg: dict, shape):
    """The flatfield profiles, whether they are applied on read or were applied
    to the written copy (flatfield.write_corrected)."""
    from ..steps.flatfield import model_dir
    from ..tiles import Correction

    if not cfg["flatfield"].get("enabled", True):
        return None
    dirs = [model_dir(work, c) for c in range(shape[1])]
    if not all((d / "profiles.npz").exists() for d in dirs):
        return None
    return Correction.from_model_dirs(dirs, shape[3:])


def _scale(work: Path, cfg: dict, nz: int):
    from ..steps.gains import GAINS_NPZ
    from ..stitching import gain_scaler

    p = work / GAINS_NPZ
    if not cfg["intensity_normalization"].get("enabled", True) or not p.exists():
        return None
    return gain_scaler(p, nz)


def _stamp(work: Path) -> dict:
    """What the sampled measurements depend on; they are redone if it changes."""
    files = ["layout.json", "tilegains.npz"]
    files += sorted(
        p.relative_to(work).as_posix() for p in work.glob("flatfield/*/profiles.npz")
    )
    return {f: (work / f).stat().st_mtime_ns for f in files if (work / f).exists()}


def _readable(work: Path) -> bool:
    from ..steps.flatfield import check_raw_sources

    raw = raw_path(work)
    if not raw.exists():
        return False
    try:
        check_raw_sources(raw)
    except RuntimeError as e:
        log.warning("image quality: %s", e)
        return False
    return True


def measure_sampled(work: Path, cfg: dict, layout: TileLayout) -> dict:
    """The measurements on sampled planes, per channel name."""
    opts = settings(cfg)
    raw = raw_path(work)
    shape = tuple(open_raw(raw).shape)
    icfg = cfg.get("import") or {}
    ceiling = int(
        int(icfg.get("saturation_value") or 65535)
        * float(icfg.get("intensity_rescaling", 1.0))
    )
    initargs = (
        str(raw),
        _correction(work, cfg, shape),
        _scale(work, cfg, shape[2]),
        ceiling,
    )
    planes = sample_planes(shape[0], shape[2], opts.get("planes_per_tile") or 8)
    counts = np.array(
        parallel.run_tasks(
            _plane,
            planes,
            n_workers(cfg),
            initializer=_init,
            initargs=initargs,
            label="image quality: planes",
            unit="planes",
            stage="image quality: planes",
            n_reports=4,
        )
    )
    n_vox = len(planes) * shape[3] * shape[4]
    return {
        name: {
            "clipping": {
                "clipped_fraction": _sig(counts[:, c].sum() / n_vox),
                "n_planes": len(planes),
            }
        }
        for c, name in enumerate(layout.channels)
    }


def run(work, cfg: dict) -> dict | None:
    """Measure and write WORK/qc/imagequality.json; returns it. Measurements
    already there are kept if nothing they depend on changed, or if the raw
    tiles are gone (--clean-work, moved source)."""
    work = Path(work)
    if not settings(cfg).get("enabled", True):
        return None
    path = work / IMAGE_QUALITY_JSON
    layout = TileLayout.load(work)
    old = _load(path) or {}
    key = {"version": VERSION, "settings": settings(cfg), "inputs": _stamp(work)}
    t0 = time.time()
    seconds = old.get("seconds")
    sampled = {
        name: {k: v for k, v in m.items() if k != "saturation"}
        for name, m in (old.get("channels") or {}).items()
    }
    sampled = sampled if any(sampled.values()) else None
    if not _readable(work):
        log.info(
            "image quality: the raw tiles cannot be read; %s",
            "keeping the earlier measurements" if sampled else "saturation only",
        )
        key = old.get("key") or key
    elif not sampled or old.get("key") != key:
        sampled = measure_sampled(work, cfg, layout)
        seconds = round(time.time() - t0, 1)
        log.info("image quality measured in %.0fs", seconds)
    imp = _load(work / "qc" / "import.json")
    out = {
        "key": key,
        "seconds": seconds,
        "channels": {
            name: {"saturation": saturation(imp, c), **(sampled or {}).get(name, {})}
            for c, name in enumerate(layout.channels)
        },
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=1))
    return out


def _load(path: Path):
    try:
        return json.loads(path.read_text()) if path.exists() else None
    except ValueError:
        return None
