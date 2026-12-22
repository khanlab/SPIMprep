"""Stitching QC report (one self-contained HTML file) for a work directory.

Sections: automatic checks (summary.json), step timings, channel selection,
flatfield models (BaSiC), registration (corrections, pair qualities and
residuals), per-tile intensity gains, image quality of the raw tiles, fused
overview (z maximum projection) and full-resolution seam crops. Charts are inline SVG with hover tooltips and
data tables; images are embedded. Ported from the Snakemake pipeline's
workflow/scripts/stitching_qc_report.py.
"""

from __future__ import annotations

import datetime
import json
import logging

import numpy as np

from .data import WorkQC
from .html import (
    CSS,
    STATUS_CSS,
    badge,
    details,
    diverging_color,
    diverging_png,
    esc,
    fmt,
    gray_png,
    grouped_bars,
    hbar_chart,
    legend,
    line_chart,
    sequential_color,
    table,
    tile_map,
)

log = logging.getLogger("spimprep")


def grid_from(values_by_tile, pos, nr, nc, tipfn):
    g = [[None] * nc for _ in range(nr)]
    for t, v in values_by_tile.items():
        if v is None or not np.isfinite(v) or t not in pos:
            continue
        r, c = pos[t]
        g[r][c] = (float(v), tipfn(t, v))
    return g


# ---------------------------------------------------------------------------
# sections
# ---------------------------------------------------------------------------


def checks_section(summary) -> str:
    rows = []
    for c in summary["checks"]:
        val = c["value"]
        if isinstance(val, list):
            val = "–".join(fmt(v) for v in val)
        elif isinstance(val, float):
            val = fmt(val, 3)
        thr = c["threshold"]
        if isinstance(thr, list):
            thr = "–".join(f"{v:g}" for v in thr)
        rows.append(
            f"<tr><td>{badge(c['status'])}</td><td>{esc(c['title'])}</td>"
            f"<td class='num'>{esc('' if val is None else val)}</td>"
            f"<td class='num'>{esc('' if thr is None else thr)}</td>"
            f"<td>{esc(c['message'])}</td></tr>"
        )
    n = summary["n_flags"]
    verdict = (
        "All checks passed."
        if n == 0
        else f"{n} check{'s' if n > 1 else ''} flagged: look at "
        + ", ".join(
            esc(c["title"].lower()) for c in summary["checks"] if c["status"] == "flag"
        )
        + " before using this result."
    )
    return (
        f"<h2 id='checks'>Checks</h2><p class='verdict'>{badge(summary['status'])} {verdict}</p>"
        "<table class='checks'><thead><tr><th>status</th><th>check</th><th>value</th>"
        "<th>limit</th><th>details</th></tr></thead><tbody>"
        + "".join(rows)
        + "</tbody></table><p class='muted'>Limits: qc.thresholds in the config "
        "(<code>spimprep config</code>). The same results are in qc/summary.json.</p>"
    )


def timings_section(q: WorkQC, cards) -> str:
    rows = [(k, v) for k, v in q.timings.items() if isinstance(v, dict)]
    if not rows:
        return ""
    total = sum(v.get("seconds", 0) for _, v in rows)
    cards.insert(0, ("total step time", f"{total / 3600:.2f} h"))

    def rss(v):
        r = v.get("peak_rss_mb") or {}
        m = max(r.get("self", 0), r.get("children", 0))
        return m / 1024 if m else None

    return (
        "<h2 id='timings'>Step timings</h2><p class='sub'>Wall time per step (qc/timings.json). "
        "Peak memory is the largest of the main process and any single worker so far, "
        "not the sum over workers.</p>"
        + hbar_chart(
            [
                (
                    k,
                    v["seconds"] / 60,
                    f"{k}: {v['seconds'] / 60:.1f} min"
                    + (f", peak RSS {rss(v):.1f} GB" if rss(v) else ""),
                )
                for k, v in rows
            ],
            unit=" min",
        )
        + details(
            "table",
            table(
                ["step", "started", "wall min", "peak RSS GB"],
                [
                    (k, v.get("started", ""), fmt(v["seconds"] / 60, 1), fmt(rss(v), 1))
                    for k, v in rows
                ],
            ),
        )
    )


def channels_section(q: WorkQC, cards) -> str:
    chan = q.channels_qc
    if not chan:
        return ""
    cards.append(
        ("registration channel", f"{chan['selected_name']} ({chan['selection']})")
    )
    rows = [
        (
            n,
            fmt(v["score"], 3),
            fmt(v["median_ncc"], 3),
            f"{v['coverage'] * 100:.0f}%",
            fmt(v["median_tissue_fraction"], 2),
            fmt(v["otsu_threshold"], 0),
        )
        for n, v in chan["channels"].items()
    ]
    bars = hbar_chart(
        [
            (
                n,
                v["score"],
                f"{n}: score {v['score']:.3f} = NCC {v['median_ncc']:.3f} × coverage {v['coverage']:.2f}",
            )
            for n, v in chan["channels"].items()
        ]
    )
    return (
        "<h2 id='channels'>Channel selection</h2><p class='sub'>Each channel is scored on the tile overlaps (stage positions): "
        "median cross-correlation of the two tiles × fraction of overlaps with tissue. "
        f"Selected for registration: <b>{esc(chan['selected_name'])}</b> ({esc(chan['selection'])}; best scoring: "
        f"{esc(list(chan['channels'])[chan['auto_index']])}).</p>"
        + bars
        + table(
            [
                "channel",
                "score",
                "median NCC",
                "coverage",
                "tissue fraction",
                "tissue threshold",
            ],
            rows,
        )
    )


def flatfield_section(q: WorkQC) -> str:
    from ..steps.flatfield import model_dir

    fl, info = [], []
    for c, name in enumerate(q.channels):
        d = model_dir(q.work, c)
        if not (d / "profiles.npz").exists():
            continue
        p = np.load(d / "profiles.npz")
        f = p["flatfield"].astype(np.float32)
        fl.append((name, f))
        fi = d / "fit_info.json"
        if fi.exists():
            j = json.loads(fi.read_text())
            info.append(
                (
                    name,
                    j.get("device"),
                    fmt(j.get("fit_time_s"), 1),
                    j.get("n_images"),
                    "×".join(map(str, j.get("fit_image_shape", []))),
                    "yes" if j.get("darkfield_fitted") else "no",
                    fmt(float(f.min()), 3),
                    fmt(float(f.max()), 3),
                )
            )
    if not fl:
        return ""
    span = max(max(1 - f.min(), f.max() - 1) for _, f in fl)
    span = max(float(span), 0.02)
    ny, nx = fl[0][1].shape
    sy, sx = max(1, ny // 420), max(1, nx // 240)
    # shown stretched to a fixed box (like the Snakemake report): tiles can be
    # very elongated (e.g. 2560 x 224)
    figs = "".join(
        f"<figure><img src='{diverging_png(f[::sy, ::sx], 1.0, span)}' "
        f"alt='flatfield {esc(n)}' style='height:420px;width:140px;image-rendering:pixelated'/>"
        f"<figcaption>{esc(n)}: {f.min():.3f}–{f.max():.3f}</figcaption></figure>"
        for n, f in fl
    )
    idx_y = np.linspace(0, ny - 1, min(ny, 200)).astype(int)
    return (
        "<h2 id='flatfield'>Flatfield (BaSiC)</h2><p class='sub'>Fitted flatfield per channel (1 = no correction; "
        f"blue below, red above, full colour at ±{span:.3f}), y vertical, stretched to a fixed size.</p>"
        f"<div class='imgrow'>{figs}</div>"
        + legend([n for n, _ in fl])
        + "<h3>Profile along y (mean over x)</h3>"
        + line_chart(
            idx_y, [(n, f.mean(1)[idx_y]) for n, f in fl], "y (px)", "flatfield"
        )
        + "<h3>Profile along x (mean over y)</h3>"
        + line_chart(
            np.arange(nx), [(n, f.mean(0)) for n, f in fl], "x (px)", "flatfield"
        )
        + (
            table(
                [
                    "channel",
                    "device",
                    "fit s",
                    "planes",
                    "fit shape",
                    "darkfield",
                    "min",
                    "max",
                ],
                info,
            )
            if info
            else ""
        )
    )


def registration_section(q: WorkQC, cards) -> str:
    A = q.affines
    if A is None:
        return ""
    pos, nr, nc = q.grid
    reg = q.registration or {}
    inc = reg.get("included") or [True] * q.layout.n_tiles
    tiles = [t.index for t in q.layout.tiles]
    sh = {t: A[k][:3, 3] for k, t in enumerate(tiles)}
    used = [sh[t] for k, t in enumerate(tiles) if inc[k]] or list(sh.values())
    med = np.median(np.array(used), axis=0)
    mag = {t: float(np.linalg.norm(v - med)) for t, v in sh.items()}
    vmax = np.percentile(list(mag.values()), 98) or 1
    excluded = [t for k, t in enumerate(tiles) if not inc[k]]
    grid = grid_from(
        mag,
        pos,
        nr,
        nc,
        lambda t, v: f"tile {t}: correction {v:.1f} µm (z,y,x {', '.join(f'{x:.1f}' for x in sh[t] - med)})"
        + ("; not registered (background)" if t in excluded else ""),
    )
    cards.append(
        ("registration correction (median)", f"{np.median(list(mag.values())):.1f} µm")
    )
    out = [
        "<h2 id='registration'>Registration</h2><p class='sub'>Size of each tile's registration correction relative to the median "
        "(µm), on the tile grid (rows = stage y, columns = stage x). Darker = larger correction."
        + (
            f" {len(excluded)} tiles without sample were not registered (identity): {', '.join(map(str, excluded))}."
            if excluded
            else ""
        )
        + "</p>"
        + tile_map(
            grid, lambda v: sequential_color(v, vmax), "registration corrections"
        )
        + details(
            "table",
            table(
                ["tile", "row", "col", "|correction| µm", "dz", "dy", "dx"],
                [
                    (
                        t,
                        pos[t][0],
                        pos[t][1],
                        fmt(mag[t], 1),
                        *[fmt(x, 1) for x in sh[t] - med],
                    )
                    for t in sorted(mag)
                ],
            ),
        )
    ]
    narrow = reg.get("narrow_pairs")
    if narrow:
        out.append(
            f"<p class='sub'>{len(narrow)} neighbouring pairs overlap by too little to "
            f"register ({min(p['overlap_px'] for p in narrow):g} px): these tiles are at "
            "their stage positions relative to each other.</p>"
        )
    pairs = reg.get("pairs")
    if pairs:
        px = float(np.mean(q.layout.spacing()[1:]))
        kept = [p for p in pairs if p["kept"]]
        res = [p["residual_um"] / px for p in kept if p.get("residual_um") is not None]
        qual = [p["quality"] for p in pairs if p.get("quality") is not None]
        cards.append(("registration pairs kept", f"{len(kept)} / {len(pairs)}"))
        hist_q = _hist_bars(qual, "quality", reg.get("quality_threshold"))
        hist_r = _hist_bars(res, "residual (px)")
        out.append(
            "<h3>Pairwise registrations</h3><p class='sub'>Quality (correlation after the pairwise registration) of every "
            f"neighbouring pair; pairs below {fmt(reg.get('quality_threshold'), 2)} are dropped before the global resolution. "
            "Residual: distance between a pair's own registration and the global solution, in in-plane voxels "
            f"(1 px = {px:.3g} µm).</p><div class='imgrow'>"
            + f"<figure>{hist_q}<figcaption>pair quality ({len(qual)} pairs)</figcaption></figure>"
            + (
                f"<figure>{hist_r}<figcaption>residual after global resolution ({len(res)} pairs)</figcaption></figure>"
                if res
                else ""
            )
            + "</div>"
            + details(
                "pairs table",
                table(
                    ["tile a", "tile b", "quality", "kept", "residual px"],
                    [
                        (
                            p["a"],
                            p["b"],
                            fmt(p.get("quality"), 3),
                            "yes" if p["kept"] else "no",
                            fmt(
                                (
                                    p["residual_um"] / px
                                    if p.get("residual_um") is not None
                                    else None
                                ),
                                2,
                            ),
                        )
                        for p in sorted(
                            pairs, key=lambda p: (p["kept"], p.get("quality") or 0)
                        )
                    ],
                ),
            )
        )
    return "".join(out)


def _hist_bars(values, label, mark=None, bins=20, width=340, height=150):
    """Small histogram (SVG) with an optional marker line (e.g. a threshold)."""
    v = np.asarray([x for x in values if x is not None and np.isfinite(x)], float)
    if not v.size:
        return ""
    lo, hi = float(v.min()), float(v.max())
    if mark is not None:
        lo, hi = min(lo, float(mark)), max(hi, float(mark))
    if hi - lo < 1e-9:
        lo, hi = lo - 0.5, hi + 0.5
    counts, edges = np.histogram(v, bins=bins, range=(lo, hi))
    ml, mb, mt = 34, 28, 8
    pw, ph = width - ml - 8, height - mt - mb
    cmax = counts.max() or 1
    bw = pw / bins
    X = lambda x: ml + pw * (x - lo) / (hi - lo)
    out = [f'<svg viewBox="0 0 {width} {height}" width="{width}" role="img">']
    for t in np.linspace(0, cmax, 3):
        y = mt + ph * (1 - t / cmax)
        out.append(
            f'<line x1="{ml}" x2="{ml + pw}" y1="{y:.1f}" y2="{y:.1f}" stroke="var(--grid)"/>'
            f'<text x="{ml - 4}" y="{y + 4:.1f}" text-anchor="end">{t:.0f}</text>'
        )
    for k, c in enumerate(counts):
        if not c:
            continue
        h = ph * c / cmax
        out.append(
            f"<g><title>{edges[k]:.3g}–{edges[k + 1]:.3g}: {c}</title>"
            f'<rect x="{ml + k * bw + 1:.1f}" y="{mt + ph - h:.1f}" width="{max(bw - 2, 1):.1f}" height="{h:.1f}" rx="2" fill="var(--series-1)"/></g>'
        )
    if mark is not None:
        out.append(
            f'<line x1="{X(mark):.1f}" x2="{X(mark):.1f}" y1="{mt}" y2="{mt + ph}" stroke="var(--series-2)" stroke-width="2">'
            f"<title>threshold {mark:g}</title></line>"
        )
    for t in np.linspace(lo, hi, 4):
        out.append(
            f'<text x="{X(t):.1f}" y="{mt + ph + 14}" text-anchor="middle">{t:.2g}</text>'
        )
    out.append(
        f'<text x="{ml + pw / 2}" y="{height - 2}" text-anchor="middle">{esc(label)}</text></svg>'
    )
    return "".join(out)


def gains_section(q: WorkQC, cards) -> str:
    gq = q.gains
    if not gq:
        return ""
    pos, nr, nc = q.grid
    chans = list(gq["channels"])

    def pct(c, k):
        v = gq["channels"][c].get(k)
        return None if v is None else v * 100

    med_before = [pct(c, "median_abs_log_ratio_before") for c in chans]
    med_after = [pct(c, "median_abs_log_ratio_after") for c in chans]
    p90_before = [pct(c, "p90_abs_log_ratio_before") for c in chans]
    p90_after = [pct(c, "p90_abs_log_ratio_after") for c in chans]
    maps = []
    for c in chans:
        tg = gq["channels"][c].get("tile_gain")
        if not tg:
            continue
        vals = dict(zip(gq["tiles"], tg))
        lo, hi = min(tg), max(tg)
        grid = grid_from(
            vals,
            pos,
            nr,
            nc,
            lambda t, v, c=c: f"{c} tile {t}: gain correction ×{1 / v:.3f} (tile {('brighter' if v > 1 else 'dimmer')} than neighbours by {abs(v - 1) * 100:.1f}%)",
        )
        maps.append(
            f"<h3>{esc(c)}</h3>"
            + tile_map(
                grid,
                lambda v, lo=lo, hi=hi: diverging_color(v, lo, hi),
                f"tile gains {c}",
            )
        )
    if all(m is not None for m in med_after):
        cards.append(
            (
                "overlap mismatch (median, after)",
                ", ".join(f"{c} {m:.2f}%" for c, m in zip(chans, med_after)),
            )
        )
    has_bars = all(v is not None for v in med_before + med_after)
    return (
        "<h2 id='gains'>Per-tile intensity gains</h2><p class='sub'>Mismatch between neighbouring tiles in their overlaps "
        "(median and 90th percentile of |log intensity ratio|, %) before and after the per-tile gains "
        f"(mode {esc(gq['mode'])}, tissue mask {esc(gq.get('mask', ''))}, {gq['n_pairs']} overlapping pairs).</p>"
        + (
            legend(["before (median)", "after (median)"])
            + grouped_bars(chans, ["before", "after"], [med_before, med_after])
            if has_bars
            else ""
        )
        + table(
            [
                "channel",
                "measurements",
                "median before",
                "median after",
                "p90 before",
                "p90 after",
                "gain range",
            ],
            [
                (
                    c,
                    gq["channels"][c]["n_measurements"],
                    fmt(a) + "%",
                    fmt(b) + "%",
                    fmt(p, 1) + "%",
                    fmt(r, 1) + "%",
                    "–".join(f"{g:.2f}" for g in gq["channels"][c]["gain_range"]),
                )
                for c, a, b, p, r in zip(
                    chans, med_before, med_after, p90_before, p90_after
                )
            ],
        )
        + "<p class='sub'>Relative brightness of each tile as measured on its overlaps (blue: dimmer, red: brighter than its "
        "neighbours; fusion divides by this).</p>" + "".join(maps)
    )


def _pct(v) -> str:
    """A fraction as %, readable from 1e-9 to 1."""
    if v is None:
        return "–"
    if v == 0:
        return "0"
    return f"{v * 100:.3g}%" if v >= 1e-6 else f"{v * 100:.0e}%"


def image_quality_section(q: WorkQC, cards) -> str:
    iq = (q.image_quality or {}).get("channels")
    if not iq:
        return ""
    return (
        "<h2 id='quality'>Image quality</h2><p class='sub'>Measured on the raw tiles, "
        "for information: these do not flag a check (qc/imagequality.json).</p>"
        + _saturation_part(q, iq, cards)
        + _sharpness_part(iq, cards)
        + _shift_part(iq, cards)
        + _stripes_part(iq)
    )


def _sharpness_part(iq: dict, cards) -> str:
    zs = {n: v["z_sharpness"] for n, v in iq.items() if v.get("z_sharpness")}
    if not zs:
        return ""
    ok = {n: z for n, z in zs.items() if z["measurable"]}
    rows = []
    for n, z in zs.items():
        if n not in ok:
            rows.append((n, f"not measurable: {z.get('reason', '')}", *["–"] * 7))
            continue
        a, b = z["z_fwhm_um"], z["xy_fwhm_um"]
        rows.append(
            (
                n,
                z["n_spots"],
                fmt(a["median"], 1),
                fmt(a["q25"], 1),
                f"×{fmt(a['worst_best_ratio'])}",
                fmt(b["median"], 1),
                f"×{fmt(b['worst_best_ratio'])}",
                *[
                    " / ".join(
                        fmt(q["z_fwhm_um"]["median"], 0)
                        for q in z["within_tile"][side]["parts"]
                    )
                    for side in ("low_x", "high_x")
                ],
            )
        )
    out = [
        "<h3>Z sharpness across x</h3><p class='sub'>Apparent width (FWHM, µm) of small bright spots along z and in "
        "x-y, by position across the sample along x, the direction the light sheet travels. Worst/best: the widest "
        "over the narrowest position (medians). A z width that changes across x while the x-y width does not means a "
        "thicker or misaligned light sheet there. Within the tiles: the light sheet's focus should be at the middle of "
        "every tile, so the z width should be lowest there and equal at the two edges. The widths include the size of the spots, so compare them within a "
        "stain, not between stains.</p>",
        table(
            [
                "channel",
                "spots",
                "z median",
                "z lower quartile",
                "z worst/best",
                "x-y median",
                "x-y worst/best",
                "z within tiles, low x",
                "z within tiles, high x",
            ],
            rows,
        ),
    ]
    if ok:
        cards.append(
            (
                "z width across x, worst/best",
                ", ".join(
                    f"{n} ×{fmt(z['z_fwhm_um']['worst_best_ratio'], 1)}"
                    for n, z in ok.items()
                ),
            )
        )
        out.append(legend(["z", "x-y"]) + "<div class='imgrow'>")
        for n, z in ok.items():
            p = z["profile"]
            x0 = p[0]["x_um"]
            xs = [(b["x_um"] - x0) / 1000 for b in p]
            ys = [
                [np.nan if b[k]["median"] is None else b[k]["median"] for b in p]
                for k in ("z_fwhm_um", "xy_fwhm_um")
            ]
            out.append(
                "<figure>"
                + line_chart(
                    xs,
                    [("z", ys[0]), ("x-y", ys[1])],
                    "position along x (mm)",
                    "FWHM (µm)",
                    width=360,
                    height=200,
                )
                + f"<figcaption>{esc(n)}</figcaption></figure>"
            )
        out.append("</div>")
        out.append(
            details(
                "profiles",
                table(
                    [
                        "channel",
                        "x (stage, µm)",
                        "spots",
                        "z median",
                        "z lower quartile",
                        "x-y median",
                    ],
                    [
                        (
                            n,
                            fmt(b["x_um"], 0),
                            b["n_spots"],
                            fmt(b["z_fwhm_um"]["median"], 1),
                            fmt(b["z_fwhm_um"]["q25"], 1),
                            fmt(b["xy_fwhm_um"]["median"], 1),
                        )
                        for n, z in ok.items()
                        for b in z["profile"]
                    ],
                ),
            )
        )
    return "".join(out)


def _shift_part(iq: dict, cards) -> str:
    sh = {n: v["channel_shift"] for n, v in iq.items() if v.get("channel_shift")}
    if not sh:
        return ""
    ref = next(iter(sh.values()))["reference"]

    def zyx(v, sign="+"):
        return ", ".join(f"{x:{sign}.1f}" for x in v)

    rows = []
    for n, s in sh.items():
        ok = s["measurable"]
        rows.append(
            (
                n,
                (
                    zyx(s["shift_um_zyx"])
                    if ok
                    else f"not measurable: {s.get('reason', '')}"
                ),
                zyx(s["spread_um_zyx"], "") if ok else "–",
                f"{s['n_reliable']} of {s['n_blocks']}",
                s["n_tiles"],
                fmt(s["median_ncc"]),
            )
        )
    done = {n: s for n, s in sh.items() if s["measurable"]}
    if done:
        cards.append(
            (
                f"shift from {ref} (z, y, x)",
                "; ".join(f"{n} {zyx(s['shift_um_zyx'])} µm" for n, s in done.items()),
            )
        )
    return (
        f"<h3>Shift between channels</h3><p class='sub'>Position of the same tissue in each channel minus that in "
        f"{esc(ref)}, the registration channel, whose transforms are applied to every channel: z, y, x in µm. Median "
        "over tiles, and the spread over tiles (1.4826 × median absolute deviation). A constant shift can be fixed "
        "after fusion; one with a large spread cannot. Blocks where the two stains share too little structure to "
        "match are left out (match quality: correlation of the fine detail).</p>"
        + table(
            [
                "channel",
                "shift z, y, x (µm)",
                "spread z, y, x (µm)",
                "blocks matched",
                "tiles",
                "median correlation",
            ],
            rows,
        )
        + (
            details(
                "per tile",
                table(
                    ["channel", "tile", "shift z, y, x (µm)", "blocks", "correlation"],
                    [
                        (
                            n,
                            t["index"],
                            zyx(t["shift_um_zyx"]),
                            t["n_blocks"],
                            fmt(t["ncc"]),
                        )
                        for n, s in done.items()
                        for t in s["tiles"]
                    ],
                ),
            )
            if done
            else ""
        )
    )


def _stripes_part(iq: dict) -> str:
    st = {n: v["stripes"] for n, v in iq.items() if v.get("stripes")}
    if not st:
        return ""
    rows = []
    for n, s in st.items():
        if not s["measurable"]:
            rows.append((n, f"not measurable: {s.get('reason', '')}", "–", "–"))
            continue
        rows.append(
            (
                n,
                f"{s['stripe_contrast'] * 100:.2f}%",
                f"{s['stripe_contrast_p90'] * 100:.2f}%",
                f"{s['detail_contrast'] * 100:.2f}%",
            )
        )
    return (
        "<h3>Stripes</h3><p class='sub'>Contrast of stripes along x (the light-sheet direction, ±15°), as a fraction of "
        "the local intensity, beyond what the tissue has in other directions. Fibres, vessels and layers along x also "
        "count. Detail contrast is that of the fine structure in the other directions: a destriping method should "
        "lower the stripe contrast without lowering the detail contrast.</p>"
        + table(
            ["channel", "stripe contrast", "in the worst tenth", "detail contrast"],
            rows,
        )
    )


def _saturation_part(q: WorkQC, iq: dict, cards) -> str:
    sat = {n: v["saturation"] for n, v in iq.items() if v.get("saturation")}
    clip = {n: v["clipping"] for n, v in iq.items() if v.get("clipping")}
    if not sat and not clip:
        return ""
    rows, maps = [], []
    pos, nr, nc = q.grid
    for name in iq:
        s, c = sat.get(name) or {}, clip.get(name) or {}
        worst = s.get("worst_tile")
        rows.append(
            (
                name,
                _pct(s.get("saturated_fraction")),
                (
                    "–"
                    if worst is None
                    else f"{_pct(s['worst_tile_fraction'])} (tile {worst})"
                ),
                fmt(s.get("n_tiles_saturated")),
                fmt(s.get("source_max")),
                fmt(s.get("source_max_voxels")),
                _pct(c.get("clipped_fraction")),
            )
        )
        if (s.get("worst_tile_fraction") or 0) < 1e-4:
            continue  # nothing to see at 0.01% per step
        ic = q.channels.index(name)
        vals = {
            t["index"]: t["saturated_fraction"][ic] * 100 for t in q.import_qc["tiles"]
        }
        vmax = max(vals.values())
        grid = grid_from(
            vals,
            pos,
            nr,
            nc,
            lambda t, v, name=name: f"{name} tile {t}: {_pct(v / 100)} of voxels saturated",
        )
        maps.append(
            f"<h4>{esc(name)}: saturated voxels per tile, %</h4>"
            + tile_map(
                grid, lambda v, m=vmax: sequential_color(v, m), f"saturation {name}"
            )
        )
    if sat:
        cards.append(
            (
                "saturated voxels",
                ", ".join(
                    f"{n} {_pct(s['saturated_fraction'])}" for n, s in sat.items()
                ),
            )
        )
    values = {s.get("saturation_value") for s in sat.values()}
    at = f" (value {', '.join(map(str, values))})" if values else ""
    planes = {c.get("n_planes") for c in clip.values()}
    return (
        f"<h3>Saturation</h3><p class='sub'>Saturated: raw voxels at the camera's maximum{esc(at)}, "
        "before any correction, over every voxel of the tiles. A large number of voxels at a highest value "
        "below that means the camera saturates lower (import.saturation_value). "
        "Clipped: voxels that were not saturated but that the flatfield and tile gains push above 65535"
        + (f", estimated on {max(planes)} planes" if planes else "")
        + ".</p>"
        + table(
            [
                "channel",
                "saturated",
                "worst tile",
                "tiles with any",
                "highest value",
                "voxels at it",
                "clipped by corrections",
            ],
            rows,
        )
        + "".join(maps)
    )


def fused_section(q: WorkQC, reader) -> str:
    figs = []
    for k, m in enumerate(reader.mips()):
        name = q.channels[k] if k < len(q.channels) else str(k)
        figs.append(
            f"<figure><img src='{gray_png(m)}' alt='fused {esc(name)}'/>"
            f"<figcaption>{esc(name)}: max projection over z</figcaption></figure>"
        )
    return (
        "<h2 id='fused'>Fused image</h2><p class='sub'>Maximum projection over z at a coarse pyramid level "
        f"({esc(reader.path)}).</p><div class='imgrow'>" + "".join(figs) + "</div>"
    )


# ---------------------------------------------------------------------------
# page
# ---------------------------------------------------------------------------


def build(q: WorkQC, summary: dict, cfg: dict, title: str | None = None) -> str:
    from .seams import FusedReader, seams_section

    title = title or q.work.resolve().name
    pos, nr, nc = q.grid
    cards = [
        ("tiles", f"{q.layout.n_tiles} ({nr} × {nc})"),
        ("channels", ", ".join(q.channels)),
    ]
    ov = [f"{k} {v:g} px" for k, v in q.axis_overlap_px.items() if v is not None]
    if ov:
        cards.append(("tile overlap", ", ".join(ov)))
    parts = []

    def section(name, fn, *a):
        try:
            parts.append(fn(*a))
        except (
            Exception
        ) as e:  # noqa: BLE001 (a broken section must not lose the report)
            log.warning("qc report: %s section failed: %s", name, e, exc_info=True)
            parts.append(
                f"<h2>{esc(name)}</h2><p class='sub'>could not build this section: "
                f"{esc(e.__class__.__name__)}: {esc(e)}</p>"
            )

    section("Step timings", timings_section, q, cards)
    section("Channel selection", channels_section, q, cards)
    section("Flatfield", flatfield_section, q)
    section("Registration", registration_section, q, cards)
    section("Per-tile intensity gains", gains_section, q, cards)
    section("Image quality", image_quality_section, q, cards)
    fused = q.fused_path
    if fused is not None and fused.exists():
        reader = None
        try:
            reader = FusedReader(fused)
        except Exception as e:  # noqa: BLE001
            log.warning("qc report: cannot read %s: %s", fused, e)
        if reader is not None:
            section("Fused image", fused_section, q, reader)
            section("Seams", seams_section, q, reader, cfg)
    else:
        parts.append(
            "<h2 id='fused'>Fused image</h2><p class='sub'>No fused image found "
            "(not fused yet, or pass it with --fused).</p>"
        )

    nav = " · ".join(
        f"<a href='#{a}'>{n}</a>"
        for a, n in (
            ("checks", "checks"),
            ("timings", "timings"),
            ("channels", "channels"),
            ("flatfield", "flatfield"),
            ("registration", "registration"),
            ("gains", "gains"),
            ("quality", "image quality"),
            ("fused", "fused"),
            ("seams", "seams"),
        )
        if f"id='{a}'" in "".join(parts) or a == "checks"
    )
    head = (
        f"<h1>Stitching QC – {esc(title)}</h1><div class='muted'>generated {datetime.datetime.now():%Y-%m-%d %H:%M} "
        f"from {esc(q.work.resolve())} · spimprep {esc(summary.get('spimprep_version', ''))}</div>"
        f"<div class='muted'>{nav}</div>"
        "<div class='cards'>"
        + "".join(
            f"<div class='card'><div class='v'>{esc(v)}</div><div class='l'>{esc(l)}</div></div>"
            for l, v in cards
        )
        + "</div>"
    )
    settings = details(
        "pipeline settings",
        "<pre style='font-size:12px;white-space:pre-wrap'>"
        + esc(json.dumps(cfg, indent=1, default=str))
        + "</pre>",
    )
    return (
        "<!doctype html><html><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>"
        f"<title>Stitching QC – {esc(title)}</title><style>{CSS}{STATUS_CSS}</style></head><body><div class='viz-root'>"
        f"{head}{checks_section(summary)}{''.join(parts)}{settings}</div></body></html>"
    )
