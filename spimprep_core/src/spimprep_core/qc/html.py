"""HTML building blocks of the QC report: page style, inline SVG charts with
hover tooltips, colour scales and embedded images (numpy + Pillow only).

Colours follow a validated palette (categorical: blue, orange, aqua; diverging
blue <-> gray <-> red; sequential blue), with light and dark themes. Ported
from the Snakemake pipeline's workflow/scripts/stitching_qc_report.py.
"""

from __future__ import annotations

import base64
import html
import io

import numpy as np

CAT = ["#2a78d6", "#eb6834", "#1baf7a"]  # categorical slots 1-3 (light)
CAT_DARK = ["#3987e5", "#d95926", "#199e70"]
SEQ = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]
DIV_NEG, DIV_MID, DIV_POS = "#2a78d6", "#f0efec", "#e34948"

CSS = """
.viz-root{color-scheme:light;--surface-1:#fcfcfb;--surface-2:#f3f2ef;--grid:#e4e3df;
--text-primary:#0b0b0b;--text-secondary:#52514e;--text-muted:#6f6e69;
--series-1:%s;--series-2:%s;--series-3:%s;font:14px/1.45 system-ui,-apple-system,"Segoe UI",sans-serif;
background:var(--surface-1);color:var(--text-primary);max-width:1180px;margin:0 auto;padding:24px}
@media (prefers-color-scheme:dark){:root:where(:not([data-theme="light"])) .viz-root{color-scheme:dark;
--surface-1:#1a1a19;--surface-2:#242423;--grid:#383835;--text-primary:#f0efec;--text-secondary:#c3c2b7;
--text-muted:#9a998f;--series-1:%s;--series-2:%s;--series-3:%s}}
:root[data-theme="dark"] .viz-root{color-scheme:dark;--surface-1:#1a1a19;--surface-2:#242423;--grid:#383835;
--text-primary:#f0efec;--text-secondary:#c3c2b7;--text-muted:#9a998f;--series-1:%s;--series-2:%s;--series-3:%s}
body{margin:0;background:#fcfcfb}@media (prefers-color-scheme:dark){body{background:#1a1a19}}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:32px 0 6px;padding-top:12px;border-top:1px solid var(--grid)}
h3{font-size:14px;margin:16px 0 4px;color:var(--text-secondary)}
.sub{color:var(--text-secondary)}.muted{color:var(--text-muted);font-size:12.5px}
.cards{display:flex;flex-wrap:wrap;gap:12px;margin:12px 0}
.card{background:var(--surface-2);border-radius:8px;padding:10px 14px;min-width:150px}
.card .v{font-size:22px;font-weight:600}.card .l{color:var(--text-secondary);font-size:12.5px}
table{border-collapse:collapse;font-size:12.5px;margin:6px 0}th,td{padding:3px 10px;border-bottom:1px solid var(--grid);text-align:right}
th:first-child,td:first-child{text-align:left}th{color:var(--text-secondary);font-weight:600}
details{margin:6px 0}summary{cursor:pointer;color:var(--text-secondary);font-size:12.5px}
svg text{fill:var(--text-secondary);font-size:11px}svg .val{fill:var(--text-primary)}
.legend{display:flex;gap:14px;font-size:12.5px;color:var(--text-secondary);margin:4px 0}
.legend span::before{content:"";display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:5px;background:var(--c)}
.seampair{display:flex;flex-wrap:wrap;gap:12px;align-items:flex-start}
.seamimg{overflow-x:auto;max-width:100%%;margin:4px 0 10px}.seamimg svg{display:block}.seamimg figcaption{font-size:12.5px;color:var(--text-secondary);margin-bottom:2px}
.imgrow{display:flex;flex-wrap:wrap;gap:12px}.imgrow figure{margin:0}.imgrow figcaption{font-size:12.5px;color:var(--text-secondary)}
img{max-width:100%%;border-radius:4px}
""" % (
    *CAT,
    *CAT_DARK,
    *CAT_DARK,
)


def esc(x):
    return html.escape(str(x))


def fmt(v, nd=2):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "–"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return f"{v:.{nd}f}"


def table(header, rows):
    h = "".join(f"<th>{esc(c)}</th>" for c in header)
    b = "".join(
        "<tr>" + "".join(f"<td>{esc(c)}</td>" for c in r) + "</tr>" for r in rows
    )
    return f"<table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table>"


def details(summary, inner):
    return f"<details><summary>{esc(summary)}</summary>{inner}</details>"


def legend(names):
    return (
        '<div class="legend">'
        + "".join(
            f'<span style="--c:var(--series-{i + 1})">{esc(n)}</span>'
            for i, n in enumerate(names)
        )
        + "</div>"
    )


# ---------------------------------------------------------------------------
# SVG charts
# ---------------------------------------------------------------------------


def hbar_chart(items, unit="", width=720, color="var(--series-1)"):
    """items: list of (label, value, tooltip). Single series, 4px rounded data end."""
    if not items:
        return ""
    lw, bh, gap = 250, 16, 8
    vmax = max(v for _, v, _ in items) or 1
    pw = width - lw - 70
    h = len(items) * (bh + gap) + 8
    out = [
        f'<svg viewBox="0 0 {width} {h}" width="100%" style="max-width:{width}px" role="img">'
    ]
    for k, (lab, v, tip) in enumerate(items):
        y = 4 + k * (bh + gap)
        w = max(2, pw * v / vmax)
        short = lab if len(lab) <= 38 else lab[:36] + "…"
        out.append(
            f'<text x="{lw - 8}" y="{y + bh - 4}" text-anchor="end"><title>{esc(lab)}</title>{esc(short)}</text>'
        )
        out.append(
            f'<g><title>{esc(tip)}</title><path d="M{lw},{y}h{w - 4}a4,4 0 0 1 4,4v{bh - 8}a4,4 0 0 1 -4,4h{-(w - 4)}z" fill="{color}"/>'
            f'<rect x="{lw}" y="{y - 3}" width="{pw + 60}" height="{bh + 6}" fill="transparent"/></g>'
        )
        out.append(
            f'<text class="val" x="{lw + w + 6}" y="{y + bh - 4}">{esc(fmt(v, 1))}{esc(unit)}</text>'
        )
    out.append("</svg>")
    return "".join(out)


def line_chart(xs, series, xlabel, ylabel, width=560, height=220, band=None):
    """series: list of (name, ys); categorical colours in fixed order; hover
    tooltips per sample (every few points)."""
    ml, mr, mt, mb = 52, 12, 10, 34
    pw, ph = width - ml - mr, height - mt - mb
    allv = np.concatenate([np.asarray(y, float) for _, y in series])
    lo, hi = np.nanpercentile(allv, 0.5), np.nanpercentile(allv, 99.5)
    pad = (hi - lo) * 0.08 or 0.01
    lo, hi = lo - pad, hi + pad
    x0, x1 = float(xs[0]), float(xs[-1])
    X = lambda x: ml + pw * (x - x0) / ((x1 - x0) or 1)
    Y = lambda y: mt + ph * (1 - (y - lo) / ((hi - lo) or 1))
    out = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px" role="img">'
    ]
    if band is not None:  # shaded x range (e.g. the tile overlap)
        out.append(
            f'<rect x="{X(band[0]):.1f}" y="{mt}" width="{X(band[1]) - X(band[0]):.1f}" height="{ph}" fill="var(--grid)" opacity="0.7"><title>overlap</title></rect>'
        )
    for t in np.linspace(lo, hi, 4):
        out.append(
            f'<line x1="{ml}" x2="{ml + pw}" y1="{Y(t):.1f}" y2="{Y(t):.1f}" stroke="var(--grid)"/>'
        )
        out.append(
            f'<text x="{ml - 6}" y="{Y(t) + 4:.1f}" text-anchor="end">{t:.2f}</text>'
        )
    for t in np.linspace(x0, x1, 5):
        out.append(
            f'<text x="{X(t):.1f}" y="{mt + ph + 16}" text-anchor="middle">{t:.0f}</text>'
        )
    out.append(
        f'<text x="{ml + pw / 2}" y="{height - 2}" text-anchor="middle">{esc(xlabel)}</text>'
    )
    out.append(
        f'<text x="12" y="{mt + ph / 2}" transform="rotate(-90 12 {mt + ph / 2})" text-anchor="middle">{esc(ylabel)}</text>'
    )
    for k, (name, ys) in enumerate(series):
        pts = " ".join(
            f"{X(x):.1f},{Y(y):.1f}" for x, y in zip(xs, ys) if np.isfinite(y)
        )
        out.append(
            f'<polyline points="{pts}" fill="none" stroke="var(--series-{k + 1})" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/>'
        )
        step = max(1, len(xs) // 40)
        for x, y in list(zip(xs, ys))[::step]:
            if np.isfinite(y):
                out.append(
                    f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="6" fill="transparent"><title>{esc(name)}: {xlabel} {x:.0f} → {y:.4f}</title></circle>'
                )
    out.append("</svg>")
    return "".join(out)


def grouped_bars(cats, groups, values, unit="%", width=560, height=200):
    """values[g][c]; groups get categorical colours; 2px surface gap between bars."""
    ml, mb, mt = 44, 30, 10
    ph = height - mt - mb
    vmax = max(max(v for v in row if v is not None) for row in values) or 1
    bw = min(24, (width - ml - 20) / (len(cats) * (len(groups) + 1)))
    out = [
        f'<svg viewBox="0 0 {width} {height}" width="100%" style="max-width:{width}px" role="img">'
    ]
    for t in np.linspace(0, vmax, 4):
        y = mt + ph * (1 - t / vmax)
        out.append(
            f'<line x1="{ml}" x2="{width - 10}" y1="{y:.1f}" y2="{y:.1f}" stroke="var(--grid)"/><text x="{ml - 6}" y="{y + 4:.1f}" text-anchor="end">{t:.1f}</text>'
        )
    slot = (width - ml - 20) / len(cats)
    for ci, c in enumerate(cats):
        cx = ml + slot * ci + slot / 2 - (len(groups) * (bw + 2)) / 2
        for gi, g in enumerate(groups):
            v = values[gi][ci]
            if v is None:
                continue
            hgt = max(1, ph * v / vmax)
            x, y = cx + gi * (bw + 2), mt + ph - hgt
            out.append(
                f'<g><title>{esc(c)} – {esc(g)}: {v:.2f}{unit}</title><path d="M{x:.1f},{mt + ph}v{-(hgt - 4):.1f}a4,4 0 0 1 4,-4h{bw - 8:.1f}a4,4 0 0 1 4,4v{hgt - 4:.1f}z" fill="var(--series-{gi + 1})"/></g>'
            )
        out.append(
            f'<text x="{ml + slot * ci + slot / 2:.1f}" y="{height - 10}" text-anchor="middle">{esc(c)}</text>'
        )
    out.append("</svg>")
    return "".join(out)


def _hex(c):
    return tuple(int(c[i : i + 2], 16) / 255 for i in (1, 3, 5))


def diverging_color(v, vmin, vmax, mid=1.0):
    a = (
        np.clip((v - mid) / ((vmax - mid) or 1), 0, 1)
        if v >= mid
        else np.clip((mid - v) / ((mid - vmin) or 1), 0, 1)
    )
    c0, c1 = np.array(_hex(DIV_MID)), np.array(_hex(DIV_POS if v >= mid else DIV_NEG))
    r = c0 + (c1 - c0) * a
    return "#" + "".join(f"{int(round(x * 255)):02x}" for x in r)


def sequential_color(v, vmax):
    k = int(np.clip(v / (vmax or 1), 0, 1) * (len(SEQ) - 1))
    return SEQ[k]


def tile_map(grid, colorfn, label, unit="", width=1100):
    """grid: 2D list (rows x cols) of (value, tooltip) or None."""
    nr, nc = len(grid), len(grid[0])
    cw = min(48, (width - 20) / nc)
    ch = cw * 1.25
    out = [
        f'<svg viewBox="0 0 {nc * cw + 4} {nr * ch + 4}" width="{min(width, nc * cw + 4):.0f}" role="img" aria-label="{esc(label)}">'
    ]
    for r in range(nr):
        for c in range(nc):
            cell = grid[r][c]
            x, y = 2 + c * cw, 2 + r * ch
            if cell is None:
                continue
            v, tip = cell
            fill = colorfn(v)
            # ink that contrasts with the cell (relative luminance of the fill)
            lum = float(
                np.dot([0.2126, 0.7152, 0.0722], [x_**2.2 for x_ in _hex(fill)])
            )
            ink = "#0b0b0b" if lum > 0.2 else "#ffffff"
            out.append(
                f'<g><title>{esc(tip)}</title><rect x="{x:.1f}" y="{y:.1f}" width="{cw - 2:.1f}" height="{ch - 2:.1f}" rx="3" fill="{fill}"/>'
                f'<text x="{x + (cw - 2) / 2:.1f}" y="{y + ch / 2 + 3:.1f}" text-anchor="middle" style="fill:{ink};font-size:9.5px">{esc(fmt(v, 2))}</text></g>'
            )
    out.append("</svg>")
    return "".join(out)


# ---------------------------------------------------------------------------
# status badges (QC checks)
# ---------------------------------------------------------------------------

STATUS_CSS = """
.badge{display:inline-block;padding:1px 8px;border-radius:10px;font-size:12px;font-weight:600;
border:1px solid currentColor}
.badge.pass{color:#137a52}.badge.flag{color:#b3401a}.badge.skip{color:var(--text-muted)}
@media (prefers-color-scheme:dark){:root:where(:not([data-theme="light"])) .badge.pass{color:#3fc28f}
:root:where(:not([data-theme="light"])) .badge.flag{color:#f08a5d}}
.verdict{font-size:15px;margin:10px 0 4px}
table.checks th,table.checks td{text-align:left;vertical-align:top}table.checks td.num{text-align:right;white-space:nowrap}
"""

STATUS_TEXT = {"pass": "pass", "flag": "flag", "skip": "skipped"}


def badge(status: str) -> str:
    return f"<span class='badge {esc(status)}'>{esc(STATUS_TEXT.get(status, status))}</span>"


# ---------------------------------------------------------------------------
# images (no matplotlib)
# ---------------------------------------------------------------------------


def _png(rgb: np.ndarray) -> str:
    from PIL import Image

    buf = io.BytesIO()
    Image.fromarray(rgb).save(buf, format="PNG", optimize=True)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


def jpeg_b64(im8, quality=90):
    from PIL import Image

    buf = io.BytesIO()
    Image.fromarray(im8).save(buf, format="JPEG", quality=quality)
    return "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode()


def gray_png(img, lo=None, hi=None, max_px=1100) -> str:
    """Grey-scale PNG of a 2-D image (percentile contrast unless lo/hi given),
    reduced by striding to at most max_px on its longest side."""
    img = np.asarray(img, np.float32)
    step = max(1, int(np.ceil(max(img.shape) / max_px)))
    img = img[::step, ::step]
    if lo is None or hi is None:
        v = img[img > 0]
        lo, hi = np.percentile(v, [1, 99.7]) if v.size else (0.0, 1.0)
    im8 = (np.clip((img - lo) / (hi - lo + 1e-9), 0, 1) * 255).astype(np.uint8)
    return _png(im8)


def diverging_png(img, center=1.0, span=None, scale=1) -> str:
    """RGB PNG of a 2-D field on the diverging scale (blue below center, red
    above; span: half range, default the largest deviation)."""
    img = np.asarray(img, np.float32)
    span = span or max(float(np.abs(img - center).max()), 1e-6)
    t = np.clip((img - center) / span, -1, 1)[..., None]
    mid = np.array(_hex(DIV_MID), np.float32)
    neg = np.array(_hex(DIV_NEG), np.float32)
    pos = np.array(_hex(DIV_POS), np.float32)
    rgb = np.where(t < 0, mid + (neg - mid) * -t, mid + (pos - mid) * t)
    rgb = (rgb * 255).round().astype(np.uint8)
    if scale > 1:
        rgb = rgb.repeat(scale, 0).repeat(scale, 1)
    return _png(rgb)
