"""Image-quality measurements of the raw tiles -> WORK/qc/imagequality.json and
the "Image quality" section of the report. Reported only: no pass/flag.

- saturation: voxels at the camera's maximum, before any correction, counted
  over all voxels during the import (qc/import.json, per tile and channel).
- clipping: voxels the camera did not saturate but that the flatfield and tile
  gains push above 65535, estimated on z planes sampled in every tile.
- z_sharpness: width of small bright spots along z and in x-y, by position
  across the sample along x, the direction the light sheet travels, and by
  position within the tiles (the sheet is thinnest at its focus, which should be
  at the middle of every tile). The widths include the size of the objects, so compare them within a stain only.
- channel_shift: displacement of each channel from the registration channel
  (whose transforms are applied to all of them), per tile.
- stripes: contrast of stripes along x, with that of the fine detail in the same
  images: removing stripes must lower the first without lowering the second.

The last three are measured on blocks of tissue spread over the sample, found on
the sampled planes (see imagemetrics for the methods).

Metrics that mind-spim-qc and SPIMquant also have use their definitions
(imagemetrics), except that these are measured on the raw tiles, not on the
fused image: their saturated_fraction is the fraction of voxels at the top of the data type in a
crop of the fused image; here it is the fraction at import.saturation_value in
the source files, over every voxel of the tiles (overlaps count twice).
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
from ..tiles import open_raw, raw_path
from . import imagemetrics as im

log = logging.getLogger("spimprep")

IMAGE_QUALITY_JSON = "qc/imagequality.json"
# raised when a measurement changes, so results of older versions are redone
VERSION = 2

# z sharpness: spots needed in a position bin, and bins needed for a profile;
# parts of the tile width in the profile within tiles
MIN_SPOTS = 20
MIN_BINS = 3
TILE_PARTS = 4
# channel shift: a block's shift counts if its correlation peak is this high and
# stands out this much from the rest. Checked on 15 scans with blocks of
# different places: almost none pass with a wrong shift, but some do at high
# zoom, so at least half of a channel's matched blocks must also agree with
# their median (within AGREE_UM). Blocks needed for a channel:
MIN_NCC = 0.1
MIN_DISTINCT = 1.3
AGREE_UM = 8.0
MIN_SHIFT_BLOCKS = 5
# reduction of the sampled planes for the tissue search
_DS = 8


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


def _init(raw, correction, scale, ceiling, spacing, ref):
    _W.update(raw=raw, correction=correction, scale=scale, ceiling=ceiling, arr=None)
    _W.update(spacing=tuple(spacing), ref=ref)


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


def _reduce(plane) -> np.ndarray:
    """Block means (_DS x _DS); incomplete blocks at the end are dropped."""
    ny, nx = (n // _DS for n in plane.shape)
    x = plane[: ny * _DS, : nx * _DS].astype(np.float32)
    return x.reshape(ny, _DS, nx, _DS).mean((1, 3))


def _plane(t: int, z: int) -> tuple:
    """Clipped voxels per channel of plane z of tile t, and the plane of the
    registration channel, reduced (for the tissue search)."""
    x = _arr()[t, :, z]
    flats = darks = None
    if _W["correction"] is not None:
        flats, darks = _W["correction"].profiles()
    f = None
    if _W["scale"] is not None:
        f = np.asarray(_W["scale"](t), np.float32)  # (c, z|1, 1, 1)
        f = f[:, z if f.shape[1] > 1 else 0]
    counts = [
        count_clipped(
            x[c],
            None if flats is None else flats[c],
            None if darks is None else darks[c],
            None if f is None else f[c],
            _W["ceiling"],
        )
        for c in range(x.shape[0])
    ]
    return counts, _reduce(x[_W["ref"]])


def sample_planes(n_tiles: int, nz: int, per_tile: int, seed: int = 0) -> list:
    """(tile, z): per_tile planes of every tile, one at random in each of
    per_tile equal ranges of z."""
    n = max(1, min(int(per_tile), nz))
    edges = np.linspace(0, nz, n + 1)
    u = np.random.default_rng(seed).random((n_tiles, n))
    z = np.minimum((edges[:-1] + u * np.diff(edges)).astype(int), nz - 1)
    return [(t, int(v)) for t in range(n_tiles) for v in z[t]]


# ---------------------------------------------------------------------------
# blocks of tissue
# ---------------------------------------------------------------------------


def _segments(n: int, size: int) -> list:
    """(start, stop) of equal parts of range(n), each at least size long (one
    part if n < 2 size)."""
    k = max(1, n // max(1, int(size)))
    e = np.linspace(0, n, k + 1).astype(int)
    return [(int(a), int(b)) for a, b in zip(e[:-1], e[1:])]


def pick_blocks(planes, reduced, layout: TileLayout, opts: dict) -> list:
    """(tile, z0, z1, y0, y1, x0, x1): up to blocks boxes around the sampled
    planes with at least min_tissue tissue, spread evenly over the tiles'
    positions along x (x_bins ranges)."""
    nz, ny, nx = (int(n) for n in layout.shape_zyx)
    cz, cy, cx = im.cell_size(layout.spacing())
    depth = min(cz, nz)
    n_blocks = int(opts.get("blocks") or 240)
    min_tissue = float(opts.get("min_tissue", 0.5))
    thr = inorm.tissue_threshold(np.stack(reduced))
    ys, xs = _segments(ny, 3 * cy), _segments(nx, 1.5 * cx)
    cand = {}
    for (t, z), r in zip(planes, reduced):
        z0 = int(np.clip(z - depth // 2, 0, nz - depth))
        for y0, y1 in ys:
            for x0, x1 in xs:
                part = r[y0 // _DS : y1 // _DS, x0 // _DS : x1 // _DS]
                if part.size and (part > thr).mean() >= min_tissue:
                    cand[(t, z0, z0 + depth, y0, y1, x0, x1)] = None
    cand = list(cand)
    if not cand:
        return []
    order = np.random.default_rng(0).permutation(len(cand))
    pos = _tile_x(layout, cand)
    edges = _x_edges(pos, opts)
    bins = np.digitize(pos, edges[1:-1])
    queues = [[cand[k] for k in order if bins[k] == b] for b in range(len(edges) - 1)]
    out = []
    # one from each position in turn, so all get about the same number
    while len(out) < n_blocks and any(queues):
        for q in queues:
            if q and len(out) < n_blocks:
                out.append(q.pop(0))
    return sorted(out)


def _tile_x(layout: TileLayout, blocks) -> np.ndarray:
    """World x (um, stage positions) of the centre of each block's tile."""
    half = layout.shape_zyx[2] * layout.spacing()[2] / 2
    return np.array([layout.tiles[b[0]].origin_um[2] + half for b in blocks])


def _x_edges(tile_x, opts: dict) -> np.ndarray:
    """Edges of up to x_bins equal ranges of the tiles' centres. Whole tiles, so
    every range has the same mix of positions within a tile."""
    n = min(int(opts.get("x_bins") or 12), len(np.unique(np.round(tile_x))))
    return np.linspace(tile_x.min(), tile_x.max() + 1e-6, n + 1)


def _block(t, z0, z1, y0, y1, x0, x1) -> dict:
    """The measurements of one block, per channel."""
    x = np.asarray(_arr()[t, :, z0:z1, y0:y1, x0:x1])
    sp, ref = _W["spacing"], _W["ref"]
    n_c, nz, ny, nx = x.shape
    _, cy, cx = im.cell_size(sp)
    spots, stripes = [], []
    side = min(ny, nx, 256)
    for c in range(n_c):
        rows = []  # x position in the tile (voxels), FWHM z, y, x
        for ya, yb in _segments(ny, cy):
            for xa, xb in _segments(nx, cx):
                at, w = im.spot_widths(x[c, :, ya:yb, xa:xb], sp, _W["ceiling"])
                rows.append(np.column_stack([at[:, 2] + x0 + xa, w]))
        spots.append(np.concatenate(rows).astype(np.float32))
        st = []  # (stripe variance, detail variance) per image
        for z in sorted({nz // 8, 3 * nz // 8, 5 * nz // 8, 7 * nz // 8}):
            for ya in range(0, ny - side + 1, side):
                xa = (nx - side) // 2
                img = x[c, z, ya : ya + side, xa : xa + side]
                st.append(im.stripes(img, sp[2]))
        stripes.append(st)
    others = [c for c in range(n_c) if c != ref]
    shifts = dict(zip(others, im.channel_shifts(x[ref], x[others], sp)))
    return dict(spots=spots, stripes=stripes, shifts=shifts)


# ---------------------------------------------------------------------------
# per channel
# ---------------------------------------------------------------------------


def _quartiles(v) -> dict:
    v = v[np.isfinite(v)]
    if not v.size:
        return {"median": None, "q25": None}
    return {"median": _sig(np.median(v)), "q25": _sig(np.percentile(v, 25))}


def _widths(fwhm) -> dict:
    """Quartiles of the widths of some spots, if there are enough."""
    n = int(np.isfinite(fwhm[:, 0]).sum())
    use = fwhm if n >= MIN_SPOTS else fwhm[:0]
    return {
        "n_spots": n,
        "z_fwhm_um": _quartiles(use[:, 0]),
        "xy_fwhm_um": _quartiles(use[:, 1:].ravel()),
    }


def _worst_best(bins, key) -> float | None:
    v = [b[key]["median"] for b in bins if b[key]["median"] is not None]
    return _sig(max(v) / min(v)) if len(v) > 1 else None


def z_sharpness(tile_x, in_tile, fwhm, edges) -> dict:
    """Spot widths (n, 3; zyx um) by position along x: tile_x, the centre of the
    spot's tile (um; edges: the bins); in_tile, the spot's position in the tile
    (0 to 1).

    profile: across the sample. within_tile: across the tiles, for the tiles on
    the low and on the high side of x (each lit by its own light sheet on a
    two-sided microscope). worst_best_ratio: the widest over the narrowest
    median of the profile; x-y pools x and y. Not measurable with fewer than
    MIN_BINS bins of MIN_SPOTS spots."""
    which = np.digitize(tile_x, edges[1:-1])
    prof = [
        {"x_um": _sig((edges[b] + edges[b + 1]) / 2, 6), **_widths(fwhm[which == b])}
        for b in range(len(edges) - 1)
    ]
    good = [p for p in prof if p["z_fwhm_um"]["median"] is not None]
    out = {"measurable": len(good) >= MIN_BINS, "n_spots": _widths(fwhm)["n_spots"]}
    if not out["measurable"]:
        out["reason"] = (
            f"fewer than {MIN_BINS} positions with {MIN_SPOTS} small bright spots"
        )
    else:
        for k in ("z_fwhm_um", "xy_fwhm_um"):
            out[k] = dict(_widths(fwhm)[k], worst_best_ratio=_worst_best(prof, k))
    out["profile"] = prof
    part = np.clip((in_tile * TILE_PARTS).astype(int), 0, TILE_PARTS - 1)
    low = tile_x < (edges[0] + edges[-1]) / 2
    out["within_tile"] = {}
    for side, m in (("low_x", low), ("high_x", ~low)):
        parts = [_widths(fwhm[m & (part == q)]) for q in range(TILE_PARTS)]
        out["within_tile"][side] = {
            "parts": parts,
            "z_worst_best_ratio": _worst_best(parts, "z_fwhm_um"),
        }
    return out


def channel_shift(tiles, results, reference: str) -> dict:
    """One channel's shifts from the reference channel: tiles, the tile of each
    block; results, (shift um zyx, ncc, distinctness) or None of each. The
    median of each tile's reliable blocks, then the median and the spread
    (1.4826 x median absolute deviation) over tiles."""
    good: dict = {}
    for t, r in zip(tiles, results):
        if r is not None and r[1] >= MIN_NCC and r[2] >= MIN_DISTINCT:
            good.setdefault(t, []).append(r)
    n = sum(map(len, good.values()))
    out = {
        "reference": reference,
        "measurable": n >= MIN_SHIFT_BLOCKS,
        "n_blocks": len(results),
        "n_reliable": n,
        "n_tiles": len(good),
        "median_ncc": (
            _sig(np.median([r[1] for r in results if r]), 3)
            if any(r is not None for r in results)
            else None
        ),
    }
    if not out["measurable"]:
        out["reason"] = "too few blocks where the two channels match"
        return out
    each = np.array([r[0] for rs in good.values() for r in rs])
    off = np.linalg.norm(each - np.median(each, axis=0), axis=1)
    if (off <= AGREE_UM).mean() < 0.5:
        out["measurable"] = False
        out["reason"] = (
            "the matched blocks disagree (matches by chance, or a shift that "
            "varies a lot)"
        )
        return out
    per = {t: np.median([r[0] for r in rs], axis=0) for t, rs in good.items()}
    v = np.array(list(per.values()))
    med = np.median(v, axis=0)
    out["shift_um_zyx"] = [round(float(x), 2) for x in med]
    out["spread_um_zyx"] = [
        round(float(x), 2) for x in 1.4826 * np.median(np.abs(v - med), axis=0)
    ]
    out["tiles"] = [
        {
            "index": t,
            "shift_um_zyx": [round(float(x), 2) for x in per[t]],
            "n_blocks": len(good[t]),
            "ncc": _sig(np.median([r[1] for r in good[t]]), 3),
        }
        for t in sorted(good)
    ]
    return out


def stripe_summary(blocks) -> dict:
    """blocks: im.stripes of every image, per block. The typical stripe contrast
    (root of the mean over the middle half of the blocks, as single images
    scatter around 0 without stripes), that of the worst tenth, and the median
    contrast of the fine detail."""
    if not blocks:
        return {"measurable": False, "reason": "no blocks of tissue found"}
    m = np.array([np.mean(b, axis=0) for b in blocks])
    v = np.sort(m[:, 0])
    k = len(v) // 4
    return {
        "measurable": True,
        "stripe_contrast": _sig(np.sqrt(max(0.0, v[k : len(v) - k].mean()))),
        "stripe_contrast_p90": _sig(np.sqrt(max(0.0, np.percentile(v, 90)))),
        "detail_contrast": _sig(np.sqrt(np.median(m[:, 1]))),
        "n_blocks": len(v),
    }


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
    files = ["layout.json", "tilegains.npz", "qc/channelscores.json"]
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
    """The measurements on sampled planes and blocks, per channel name."""
    opts = settings(cfg)
    raw = raw_path(work)
    shape = tuple(open_raw(raw).shape)
    spacing = layout.spacing()
    ref = _reference(work, layout)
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
        tuple(layout.spacing()),
        ref,
    )
    planes = sample_planes(shape[0], shape[2], opts.get("planes_per_tile") or 8)
    res = _run(_plane, planes, cfg, initargs, "planes")
    counts = np.array([r[0] for r in res])
    n_vox = len(planes) * shape[3] * shape[4]
    out = {
        name: {
            "clipping": {
                "clipped_fraction": _sig(counts[:, c].sum() / n_vox),
                "n_planes": len(planes),
            }
        }
        for c, name in enumerate(layout.channels)
    }
    blocks = pick_blocks(planes, [r[1] for r in res], layout, opts)
    del res
    log.info("image quality: %d blocks of tissue", len(blocks))
    results = _run(_block, blocks, cfg, initargs, "blocks") if blocks else []
    if blocks:
        tile_x = _tile_x(layout, blocks)
        edges = _x_edges(tile_x, opts)
    tiles = [layout.tiles[b[0]].index for b in blocks]
    for c, name in enumerate(layout.channels):
        if not blocks:
            none = {"measurable": False, "reason": "no blocks of tissue found"}
            out[name].update(z_sharpness=none, stripes=none)
            continue
        spots = [r["spots"][c] for r in results]
        allspots = np.concatenate(spots)
        out[name]["z_sharpness"] = z_sharpness(
            np.repeat(tile_x, [len(v) for v in spots]),
            (allspots[:, 0] + 0.5) / shape[4],
            allspots[:, 1:],
            edges,
        )
        if c != ref:
            out[name]["channel_shift"] = channel_shift(
                tiles, [r["shifts"][c] for r in results], layout.channels[ref]
            )
        out[name]["stripes"] = stripe_summary([r["stripes"][c] for r in results])
    return out


def _run(func, tasks, cfg, initargs, unit) -> list:
    return parallel.run_tasks(
        func,
        tasks,
        n_workers(cfg),
        initializer=_init,
        initargs=initargs,
        label=f"image quality: {unit}",
        unit=unit,
        stage=f"image quality: {unit}",
        n_reports=4,
    )


def _reference(work: Path, layout: TileLayout) -> int:
    """The registration channel (as qc.data.WorkQC.selected_channel)."""
    for f, k in (
        ("channelscores", "selected_name"),
        ("registration", "registration_channel"),
    ):
        name = (_load(work / "qc" / f"{f}.json") or {}).get(k)
        if name in layout.channels:
            return layout.channels.index(name)
    return 0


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
