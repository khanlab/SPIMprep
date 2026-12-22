"""Automatic stitching checks: each is pass, flag (look at the result before
using it) or skip (its input is missing), with the measured value and the
threshold (qc.thresholds in the config). The summary goes to
WORK/qc/summary.json, for unattended runs and notifications:

  {"status": "pass" | "flag", "n_flags": 1, "flags": ["registration_pairs"],
   "checks": [{"id", "title", "status", "value", "threshold", "message",
               "details"}, ...], ...}
"""

from __future__ import annotations

import datetime
import json
from pathlib import Path

import numpy as np

from .. import __version__
from ..io.measurement_info import OME_TOLERANCE_UM, SOURCE_INFO, SOURCE_OME
from .data import WorkQC

SUMMARY_JSON = "summary.json"


def _check(id_, title, status, value=None, threshold=None, message="", **details):
    return {
        "id": id_,
        "title": title,
        "status": status,
        "value": value,
        "threshold": threshold,
        "message": message,
        "details": details,
    }


def _skip(id_, title, why):
    return _check(id_, title, "skip", message=why)


def _r(v, nd=3):
    return None if v is None else round(float(v), nd)


# ---------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------


def check_positions(q: WorkQC, th: dict) -> dict:
    title = "Tile position source"
    pos = q.positions
    src = pos.get("source")
    if not src:
        return _skip("tile_positions_source", title, "not recorded in layout.json")
    diff = pos.get("max_difference_to_source_um")
    bad = src == SOURCE_OME
    msg = "stage positions from measurementInfo.txt"
    if bad:
        msg = (
            "positions from the OME metadata (--allow-ome-positions): the planned "
            f"grid, which can be wrong; {pos.get('reason')}"
        )
    elif src != SOURCE_INFO:
        msg = f"source of the reused positions: {src}"
    elif pos.get("ome") and pos["ome"]["max_difference_um"] > OME_TOLERANCE_UM:
        msg += (
            f"; the OME metadata is wrong for this scan (steps {pos['ome']['step_um']} "
            f"instead of {pos['step_um']} um) and was not used"
        )
    if diff is not None and diff > OME_TOLERANCE_UM:
        bad = True
        msg += (
            f"; the reused positions differ from the source's by up to {diff:.0f} um"
        )
    return _check(
        "tile_positions_source",
        title,
        "flag" if bad else "pass",
        src,
        SOURCE_INFO,
        msg,
        **{k: v for k, v in pos.items() if k != "source"},
    )


def check_tile_overlap(q: WorkQC, th: dict) -> dict:
    title = "Tile overlap"
    ov = q.axis_overlap_px
    vals = {k: v for k, v in ov.items() if v is not None}
    if not vals:
        return _skip("tile_overlap", title, "a single tile")
    lim = float(th.get("min_overlap_px", 24))
    sp = dict(zip("zyx", q.layout.spacing()))
    um = {k: round(v * float(sp[k]), 1) for k, v in vals.items()}
    narrow = [k for k, v in vals.items() if v < lim]
    gap = [k for k in narrow if vals[k] < 0]
    msg = ", ".join(f"{k}: {v:g} px ({um[k]:g} um)" for k, v in vals.items())
    if gap:
        msg += f"; there are gaps between the tiles in {' and '.join(gap)}"
    elif narrow:
        msg += (
            f"; too narrow in {' and '.join(narrow)} to register reliably: the "
            "stage positions are used there"
        )
    return _check(
        "tile_overlap",
        title,
        "flag" if narrow else "pass",
        min(vals.values()),
        lim,
        msg,
        overlap_px=ov,
        overlap_um=um,
    )


def check_missing_tiles(q: WorkQC, th: dict) -> dict:
    title = "Missing tiles"
    pos, nr, nc = q.grid
    taken = set(pos.values())
    missing = [(r, c) for r in range(nr) for c in range(nc) if (r, c) not in taken]
    lim = int(th.get("max_missing_tiles", 0))
    return _check(
        "tiles_missing",
        title,
        "pass" if len(missing) <= lim else "flag",
        len(missing),
        lim,
        f"{q.layout.n_tiles} tiles on a {nr} x {nc} grid"
        + (f", {len(missing)} grid positions without a tile" if missing else ""),
        missing_row_col=[list(m) for m in missing],
        rows=nr,
        cols=nc,
    )


def check_empty_tiles(q: WorkQC, th: dict) -> dict:
    title = "Empty tiles"
    if not q.import_qc:
        return _skip("tiles_empty", title, "no qc/import.json (import step)")
    zf = float(th.get("empty_zero_fraction", 0.99))
    empty = [
        t["index"]
        for t in q.import_qc["tiles"]
        if all(m == 0 or z >= zf for m, z in zip(t["max"], t["zero_fraction"]))
    ]
    lim = int(th.get("max_empty_tiles", 0))
    return _check(
        "tiles_empty",
        title,
        "pass" if len(empty) <= lim else "flag",
        len(empty),
        lim,
        (
            f"tiles {', '.join(map(str, empty))} are (nearly) all zero in every channel"
            if empty
            else "every tile has data"
        ),
        tiles=empty,
    )


def check_channel_score(q: WorkQC, th: dict) -> dict:
    title = "Registration channel"
    if not q.channels_qc:
        return _skip("channel_score", title, "no qc/channelscores.json")
    name = q.channels_qc["selected_name"]
    v = q.channels_qc["channels"][name]
    lo_s = float(th.get("min_channel_score", 0.3))
    lo_n = float(th.get("min_channel_ncc", 0.5))
    ok = v["score"] >= lo_s and v["median_ncc"] >= lo_n
    return _check(
        "channel_score",
        title,
        "pass" if ok else "flag",
        _r(v["score"]),
        lo_s,
        f"{name} ({q.channels_qc['selection']}): score {v['score']:.2f} "
        f"(median overlap NCC {v['median_ncc']:.2f} x coverage {v['coverage']:.2f})",
        channel=name,
        median_ncc=_r(v["median_ncc"]),
        min_median_ncc=lo_n,
        coverage=_r(v["coverage"]),
    )


def _pairs(q: WorkQC):
    return (q.registration or {}).get("pairs")


def check_pairs_kept(q: WorkQC, th: dict) -> dict:
    title = "Registration pairs"
    pairs = _pairs(q)
    if pairs is None:
        return _skip(
            "registration_pairs", title, "no pair metrics in registration.json"
        )
    narrow = (q.registration or {}).get("narrow_pairs") or []
    skipped = (
        f"; {len(narrow)} pairs with too little overlap were not registered"
        if narrow
        else ""
    )
    if not pairs:
        return _check(
            "registration_pairs",
            title,
            "flag",
            0.0,
            th.get("min_pairs_kept", 0.5),
            "no tile pairs were registered" + skipped,
            n_narrow=len(narrow),
        )
    kept = [p for p in pairs if p["kept"]]
    frac = len(kept) / len(pairs)
    lim = float(th.get("min_pairs_kept", 0.5))
    rejected = [[p["a"], p["b"], _r(p["quality"])] for p in pairs if not p["kept"]]
    return _check(
        "registration_pairs",
        title,
        "pass" if frac >= lim else "flag",
        _r(frac),
        lim,
        f"{len(kept)} of {len(pairs)} pairs passed the quality filter "
        f"(quality >= {q.registration.get('quality_threshold', 'threshold')})"
        + skipped,
        n_pairs=len(pairs),
        n_narrow=len(narrow),
        n_kept=len(kept),
        rejected_a_b_quality=rejected,
    )


def check_residuals(q: WorkQC, th: dict) -> dict:
    title = "Registration residuals"
    pairs = _pairs(q)
    res = [p["residual_um"] for p in pairs or [] if p.get("residual_um") is not None]
    if not res:
        return _skip(
            "registration_residuals", title, "no pair residuals in registration.json"
        )
    px = float(np.mean(q.layout.spacing()[1:]))
    res_px = np.array(res) / px
    med_lim = float(th.get("max_median_residual_px", 2.0))
    max_lim = float(th.get("max_residual_px", 10.0))
    ok = np.median(res_px) <= med_lim and res_px.max() <= max_lim
    worst = sorted(
        [p for p in pairs if p.get("residual_um") is not None],
        key=lambda p: -p["residual_um"],
    )[:5]
    return _check(
        "registration_residuals",
        title,
        "pass" if ok else "flag",
        _r(np.median(res_px), 2),
        med_lim,
        f"pairwise vs global registration: median {np.median(res_px):.2f} px, "
        f"max {res_px.max():.2f} px (limits {med_lim:g} / {max_lim:g}; "
        f"1 px = {px:.3g} um)",
        max_px=_r(res_px.max(), 2),
        max_limit_px=max_lim,
        worst_a_b_px=[[p["a"], p["b"], _r(p["residual_um"] / px, 2)] for p in worst],
    )


def neighbour_shifts(q: WorkQC) -> list:
    """Per face-neighbour overlap: registration shift of b relative to a across
    the seam (um), and the overlap width (um)."""
    A = q.affines
    if A is None:
        return []
    out = []
    for o in q.overlaps:
        d = A[q.tile_pos(o.b)][:3, 3] - A[q.tile_pos(o.a)][:3, 3]
        out.append((o, float(d[o.axis]), float(np.linalg.norm(d))))
    return out


def check_displacement(q: WorkQC, th: dict) -> dict:
    title = "Tile displacement vs stage positions"
    if q.affines is None:
        return _skip("tile_displacement", title, "no affines.npz (register step)")
    sh = neighbour_shifts(q)
    if not sh:
        return _skip("tile_displacement", title, "no overlapping neighbours")
    lim = float(th.get("max_shift_overlap_fraction", 0.5))
    frac = np.array([abs(d) / max(o.width_um, 1e-9) for o, d, _ in sh])
    k = int(np.argmax(frac))
    o, d, _ = sh[k]
    bad = [
        [o.a, o.b, _r(d, 1), _r(o.width_um, 1)]
        for (o, d, _), f in zip(sh, frac)
        if f > lim
    ]
    mags = np.array([m for *_, m in sh])
    return _check(
        "tile_displacement",
        title,
        "pass" if frac.max() <= lim else "flag",
        _r(frac.max()),
        lim,
        f"largest shift across a seam: tiles {o.a}-{o.b} by {d:+.1f} um, "
        f"{frac.max() * 100:.0f}% of the {o.width_um:.0f} um overlap "
        f"(median shift between neighbours {np.median(mags):.1f} um)",
        median_shift_um=_r(np.median(mags), 1),
        max_shift_um=_r(mags.max(), 1),
        over_limit_a_b_shift_width_um=bad,
    )


def check_gain_range(q: WorkQC, th: dict) -> dict:
    title = "Tile gain range"
    if not q.gains:
        return _skip("gain_range", title, "no qc/tilegains.json (gains disabled?)")
    lo, hi = (float(v) for v in th.get("gain_range", [0.67, 1.5]))
    per = {c: v["gain_range"] for c, v in q.gains["channels"].items()}
    gmin = min(r[0] for r in per.values())
    gmax = max(r[1] for r in per.values())
    out = [c for c, r in per.items() if r[0] < lo or r[1] > hi]
    return _check(
        "gain_range",
        title,
        "flag" if out else "pass",
        [_r(gmin), _r(gmax)],
        [lo, hi],
        f"gains {gmin:.2f}-{gmax:.2f} over all channels"
        + (f"; outside {lo:g}-{hi:g} in {', '.join(out)}" if out else ""),
        per_channel={c: [_r(a), _r(b)] for c, (a, b) in per.items()},
    )


def check_mismatch(q: WorkQC, th: dict) -> dict:
    title = "Overlap mismatch after gains"
    if not q.gains:
        return _skip(
            "overlap_mismatch", title, "no qc/tilegains.json (gains disabled?)"
        )
    med_lim = float(th.get("max_median_mismatch", 0.03))
    p90_lim = float(th.get("max_p90_mismatch", 0.15))
    per, out = {}, []
    for c, v in q.gains["channels"].items():
        m, p = v.get("median_abs_log_ratio_after"), v.get("p90_abs_log_ratio_after")
        per[c] = [_r(m, 4), _r(p, 4)]
        if (m is not None and m > med_lim) or (p is not None and p > p90_lim):
            out.append(c)
    meds = [v[0] for v in per.values() if v[0] is not None]
    if not meds:
        return _skip("overlap_mismatch", title, "no overlap measurements")
    worst = max(per, key=lambda c: per[c][0] or 0)
    return _check(
        "overlap_mismatch",
        title,
        "flag" if out else "pass",
        _r(max(meds), 4),
        med_lim,
        f"median |log ratio| in the overlaps up to {max(meds) * 100:.1f}% ({worst}); "
        f"90th percentile up to {max(v[1] or 0 for v in per.values()) * 100:.1f}%"
        + (f"; over the limits in {', '.join(out)}" if out else ""),
        per_channel_median_p90=per,
        p90_limit=p90_lim,
    )


def check_fused(q: WorkQC, th: dict) -> dict:
    title = "Fused output"
    if not q.fusion:
        return _check("fused", title, "flag", None, None, "not fused yet")
    outs = q.fusion.get("outputs") or {}
    missing = [p for p in outs.values() if not Path(p).exists()]
    shape = q.fusion.get("output_shape_czyx")
    return _check(
        "fused",
        title,
        "flag" if missing else "pass",
        None,
        None,
        (f"missing: {', '.join(missing)}" if missing else "written")
        + (f"; shape (c, z, y, x) {shape}" if shape else ""),
        outputs=outs,
    )


CHECKS = [
    check_positions,
    check_tile_overlap,
    check_missing_tiles,
    check_empty_tiles,
    check_channel_score,
    check_pairs_kept,
    check_residuals,
    check_displacement,
    check_gain_range,
    check_mismatch,
    check_fused,
]


def evaluate(q: WorkQC, cfg: dict) -> dict:
    th = ((cfg or {}).get("qc") or {}).get("thresholds") or {}
    checks = []
    for fn in CHECKS:
        try:
            checks.append(fn(q, th))
        except Exception as e:  # noqa: BLE001 (one broken check must not stop QC)
            checks.append(
                _check(
                    fn.__name__.removeprefix("check_"),
                    fn.__name__,
                    "flag",
                    message=f"check failed: {e.__class__.__name__}: {e}",
                )
            )
    flags = [c["id"] for c in checks if c["status"] == "flag"]
    return {
        "status": "flag" if flags else "pass",
        "n_flags": len(flags),
        "flags": flags,
        "generated": datetime.datetime.now().isoformat(timespec="seconds"),
        "spimprep_version": __version__,
        "work": str(q.work.resolve()),
        "n_tiles": q.layout.n_tiles,
        "channels": q.channels,
        "registration_channel": q.selected_channel,
        "checks": checks,
    }


def write_summary(summary: dict, work) -> Path:
    p = Path(work) / "qc" / SUMMARY_JSON
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(summary, indent=1, default=_jsonable))
    return p


def _jsonable(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)
