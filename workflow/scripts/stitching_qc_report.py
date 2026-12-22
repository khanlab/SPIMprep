"""Per-subject stitching QC report (self-contained HTML).

Sections: step timings (benchmarks), channel selection (score_overlap_channels),
flatfield models (BaSiC), registration corrections (affines), per-tile intensity
gains (estimate_tile_gains), fused overview (z max projection) and full-resolution
seam crops (z-slab max projection around tile-pair overlaps, intensity across the
seam).
Charts are inline SVG with hover tooltips and data tables; images are embedded PNG.
Colours follow a validated palette (categorical: blue, orange, aqua; diverging
blue <-> gray <-> red; sequential blue), with light and dark themes.

Can run without Snakemake: see the `inputs` block at the bottom (snakemake object
or a namespace with the same attributes).
"""

from __future__ import annotations

import base64
import datetime
import glob
import html
import io
import json
import os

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


def png_b64(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight", transparent=True)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()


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
# data helpers
# ---------------------------------------------------------------------------


def tile_grid(md):
    ch = md["channels"][0]
    tiles = list(md["chunks"])
    ox = np.array(
        [md["lookup_tile_offset_x"][f"tile-{t}_chan-{ch}_z-0000"] for t in tiles]
    )
    oy = -np.array(
        [md["lookup_tile_offset_y"][f"tile-{t}_chan-{ch}_z-0000"] for t in tiles]
    )
    cols, rows = np.unique(np.round(ox, 1)), np.unique(np.round(oy, 1))
    pos = {
        t: (
            int(np.searchsorted(rows, round(y, 1))),
            int(np.searchsorted(cols, round(x, 1))),
        )
        for t, x, y in zip(tiles, ox, oy)
    }
    return tiles, pos, len(rows), len(cols)


def grid_from(values_by_tile, pos, nr, nc, tipfn):
    g = [[None] * nc for _ in range(nr)]
    for t, v in values_by_tile.items():
        if v is None or not np.isfinite(v):
            continue
        r, c = pos[t]
        g[r][c] = (float(v), tipfn(t, v))
    return g


def benchmark_rows(bench_glob):
    rows = []
    for f in sorted(glob.glob(bench_glob)):
        try:
            with open(f) as fp:
                lines = fp.read().strip().splitlines()
            vals = dict(zip(lines[0].split("\t"), lines[-1].split("\t")))
            rule = f.split(os.sep)[-2]
            # entity values after the acquisition, e.g.
            # ..._acq-blaze4x_stain-CD31_device-cuda_benchmark.tsv -> "CD31, cuda"
            ents = (
                os.path.basename(f)
                .replace("_benchmark.tsv", "")
                .split("_acq-")[-1]
                .split("_")[1:]
            )
            tag = ", ".join(e.split("-", 1)[-1] for e in ents)
            rows.append(
                (
                    f"{rule} ({tag})" if tag else rule,
                    float(vals["s"]),
                    float(vals.get("max_rss", "nan")),
                    float(vals.get("mean_load", "nan")) / 100,
                )
            )
        except Exception:
            continue
    return rows


def fused_overview(path, max_px=1100):
    """z max projections per channel at a coarse level; returns (list of 2D arrays,
    level spacing yx (um), origin yx (um))."""
    if path.endswith(".ims"):
        import h5py

        f = h5py.File(path, "r")
        levels = sorted(f["DataSet"], key=lambda k: int(k.split()[-1]))
        n_ch = len(f[f"DataSet/{levels[0]}/TimePoint 0"])
        s = lambda v: b"".join(v).decode()
        img = f["DataSetInfo/Image"].attrs
        ext = [
            float(s(img[f"ExtMax{i}"])) - float(s(img[f"ExtMin{i}"])) for i in (1, 0)
        ]
        for lv in levels:
            g = f[f"DataSet/{lv}/TimePoint 0/Channel 0"]
            sz = [
                int(s(g.attrs[k])) for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX")
            ]
            if max(sz[1:]) <= max_px:
                break
        mips = []
        for c in range(n_ch):
            g = f[f"DataSet/{lv}/TimePoint 0/Channel {c}"]
            mips.append(g["Data"][: sz[0], : sz[1], : sz[2]].max(axis=0))
        return mips, (ext[0] / sz[1], ext[1] / sz[2]), (0.0, 0.0)
    import zarr

    grp = zarr.open_group(path, mode="r")
    attrs = dict(grp.attrs)
    attrs = attrs.get("ome", attrs)
    ms = attrs["multiscales"][0]
    for ds in ms["datasets"]:
        a = grp[ds["path"]]
        if max(a.shape[-2:]) <= max_px:
            break
    tr = {t["type"]: t for t in ds["coordinateTransformations"]}
    sc = tr["scale"]["scale"]
    orig = tr.get("translation", {"translation": [0] * len(sc)})["translation"]
    data = a[0] if a.ndim == 5 else a
    return (
        [data[c].max(axis=0) for c in range(data.shape[0])],
        (sc[-2], sc[-1]),
        (orig[-2], orig[-1]),
    )


# ---------------------------------------------------------------------------
# seams: full-resolution crops of the fused volume around tile-pair overlaps
# ---------------------------------------------------------------------------


class FusedReader:
    """Reads (channel, z, y, x) boxes from a fused OME-Zarr or .ims at a pyramid
    level; `factors[level]` is the downsampling of that level (zyx) vs level 0."""

    def __init__(self, path):
        self.path = path
        if path.endswith(".ims"):
            import h5py

            self.f = h5py.File(path, "r")
            s = lambda v: b"".join(v).decode()
            names = sorted(self.f["DataSet"], key=lambda k: int(k.split()[-1]))
            self.levels, sizes = [], []
            for lv in names:
                g = self.f[f"DataSet/{lv}/TimePoint 0"]
                ch = [g[f"Channel {c}"] for c in range(len(g))]
                sizes.append(
                    [
                        int(s(ch[0].attrs[k]))
                        for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX")
                    ]
                )
                self.levels.append([c["Data"] for c in ch])
            self.n_ch = len(self.levels[0])
        else:
            import zarr

            grp = zarr.open_group(path, mode="r")
            attrs = dict(grp.attrs)
            ms = attrs.get("ome", attrs)["multiscales"][0]
            self.levels, sizes = [], []
            for ds in ms["datasets"]:
                a = grp[ds["path"]]
                self.levels.append(a)
                sizes.append(list(a.shape[-3:]))
            self.n_ch = self.levels[0].shape[-4]
        self.shape = sizes[0]
        self.factors = [np.array(sizes[0], float) / np.array(sz, float) for sz in sizes]
        self.sizes = sizes

    def read(self, level, c, box):
        """box: ((z0, z1), (y0, y1), (x0, x1)) in this level's pixels, clipped;
        returns a float32 array (zero outside the volume)."""
        sz = self.sizes[level]
        lo = [max(0, int(b[0])) for b in box]
        hi = [min(n, int(b[1])) for b, n in zip(box, sz)]
        out = np.zeros([int(b[1]) - int(b[0]) for b in box], np.float32)
        if any(h <= l for l, h in zip(lo, hi)):
            return out
        sl = tuple(slice(l, h) for l, h in zip(lo, hi))
        if isinstance(self.levels[level], list):  # ims: per channel datasets
            data = self.levels[level][c][sl]
        else:
            a = self.levels[level]
            data = a[(0, c) + sl] if a.ndim == 5 else a[(c,) + sl]
        dst = tuple(slice(l - int(b[0]), h - int(b[0])) for l, h, b in zip(lo, hi, box))
        out[dst] = data
        return out


def seam_overlaps(md, affines_path, gains_qc, sel_name):
    """Face-neighbour overlaps at registered positions (world boxes), with the
    overlap mismatch after the gains for the selected channel when available."""
    import sys

    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    from lib import intensity_normalization as inorm

    ch = md["channels"][0]
    tiles = list(md["chunks"])
    _, nz, ny, nx = md["shape"]
    spacing = np.array(
        [md["physical_size_z"], md["physical_size_y"], md["physical_size_x"]], float
    )
    origins = np.array(
        [
            [
                -md["lookup_tile_offset_z"][f"tile-{t}_chan-{ch}_z-0000"],
                -md["lookup_tile_offset_y"][f"tile-{t}_chan-{ch}_z-0000"],
                md["lookup_tile_offset_x"][f"tile-{t}_chan-{ch}_z-0000"],
            ]
            for t in tiles
        ]
    )
    aff = (
        np.load(affines_path) if affines_path and os.path.exists(affines_path) else None
    )
    affines = [aff[f"tile_{t}"] if aff is not None else np.eye(4) for t in tiles]
    boxes = inorm.tile_world_boxes(origins, spacing, (nz, ny, nx), affines)
    # fused volume origin: union of the stage-position boxes (as in fusion)
    f_origin = np.min(
        [
            b[0]
            for b in inorm.tile_world_boxes(
                origins, spacing, (nz, ny, nx), [np.eye(4)] * len(tiles)
            )
        ],
        axis=0,
    )
    mism = {}
    if gains_qc:
        cq = gains_qc["channels"].get(sel_name) or next(
            iter(gains_qc["channels"].values())
        )
        for (ta, tb), v in zip(gains_qc["pairs"], cq.get("pair_log_ratio_after", [])):
            if v is not None:
                mism[(int(ta), int(tb))] = mism[(int(tb), int(ta))] = abs(v)
    overlaps = []
    pairs = inorm.face_neighbours(
        inorm.pairwise_overlaps(boxes, np.array([0, 16, 16]) * spacing),
        spacing,
        (ny, nx),
    )
    for i, j, (lo, hi) in pairs:
        ext = (hi - lo) / spacing
        a, b = int(tiles[i]), int(tiles[j])
        overlaps.append(
            dict(
                a=a,
                b=b,
                lo=lo,
                hi=hi,
                mism=mism.get((a, b)),
                axis=1 if ext[1] / ny < ext[2] / nx else 2,
            )
        )  # thin axis
    return overlaps, f_origin, spacing, inorm


def choose_seams(overlaps, n_seams, pairs_override=None, min_tissue=0.5):
    """Seams to show: requested pairs, then per orientation n/2 seams among the
    overlaps whose best window is mostly tissue, spread from the median to the
    largest mismatch after gains (always including the largest); without gains
    QC, the overlaps with the most tissue."""
    chosen = []
    for pr in pairs_override or []:
        for o in overlaps:
            if {o["a"], o["b"]} == {int(pr[0]), int(pr[1])}:
                o["why"] = "requested"
                chosen.append(o)
    per_axis = max(1, (n_seams - len(chosen)) // 2)
    for axis in (2, 1):
        cand = [
            o
            for o in overlaps
            if o["axis"] == axis and o not in chosen and o["tissue"] >= min_tissue
        ]
        if not cand:  # little tissue anywhere: best available
            cand = sorted(
                [o for o in overlaps if o["axis"] == axis and o not in chosen],
                key=lambda o: -o["tissue"],
            )[:per_axis]
        meas = sorted(
            [o for o in cand if o["mism"] is not None], key=lambda o: o["mism"]
        )
        if meas:
            idx = sorted(
                {
                    int(round(v))
                    for v in np.linspace((len(meas) - 1) / 2, len(meas) - 1, per_axis)
                }
            )
            for k in idx:
                o = meas[k]
                rank = (
                    "largest"
                    if k == len(meas) - 1
                    else f"percentile {100 * k / max(1, len(meas) - 1):.0f}"
                )
                o["why"] = (
                    f"mismatch after gains {o['mism'] * 100:.1f}% ({rank} of {len(meas)})"
                )
                chosen.append(o)
        else:
            for o in sorted(cand, key=lambda o: -o["tissue"])[:per_axis]:
                o["why"] = f"tissue {o['tissue'] * 100:.0f}% of the overlap"
                chosen.append(o)
    return chosen


def place_seam(reader, ov, f_origin, spacing, thr, lv, length_px, z_slab):
    """On a coarse level: the z slab and window along the seam where the overlap
    band is most covered by tissue (selected channel above thr). Sets ov['tissue']
    (that coverage) and ov['place'] (z centre, along centre; level-0 voxels)."""
    from scipy import ndimage as ndi

    lo = (ov["lo"] - f_origin) / spacing
    hi = (ov["hi"] - f_origin) / spacing
    ax = ov["axis"]
    along = 3 - ax
    f = reader.factors[lv]
    box = [None] * 3
    for k in range(3):
        box[k] = (int(np.floor(lo[k] / f[k])), int(np.ceil(hi[k] / f[k])))
    coarse = reader.read(lv, ov["sel_c"], box)
    frac = (coarse > thr).mean(axis=ax)  # (z, along)
    wz = max(1, min(frac.shape[0], int(round(z_slab / f[0]))))
    wa = max(
        1,
        min(
            frac.shape[1], int(round(min(length_px, hi[along] - lo[along]) / f[along]))
        ),
    )
    sm = ndi.uniform_filter(frac, (wz, wa), mode="constant", cval=0.0)
    iz, ia = np.unravel_index(np.argmax(sm), sm.shape)
    ov["tissue"] = float(sm[iz, ia]) if sm.size else 0.0
    ov["place"] = (lo[0] + (iz + 0.5) * f[0], lo[along] + (ia + 0.5) * f[along])


def seam_crop(reader, ov, f_origin, spacing, length_px=1024, margin_px=200, z_slab=32):
    """Max projection over a z slab of a full-resolution crop around one overlap:
    the overlap plus margin_px on each side across the seam, up to length_px
    along it, at the placement from place_seam. Returns dict(mips [c, rows, cols],
    band (start, stop) across the seam, ...); the seam runs vertically in the
    image (rows = along the seam)."""
    lo = (ov["lo"] - f_origin) / spacing
    hi = (ov["hi"] - f_origin) / spacing
    ax = ov["axis"]  # 1: tiles stacked in y (seam along x); 2: side by side in x
    along = 3 - ax
    zc, ac = ov["place"]
    L = int(min(length_px, hi[along] - lo[along]))
    a0 = int(np.clip(ac - L / 2, lo[along], hi[along] - L))
    z0 = int(max(0, zc - z_slab / 2))
    c0, c1 = int(np.floor(lo[ax])) - margin_px, int(np.ceil(hi[ax])) + margin_px
    full = [(z0, z0 + z_slab), None, None]
    full[ax] = (c0, c1)
    full[along] = (a0, a0 + L)
    mips = []
    for c in range(reader.n_ch):
        m = reader.read(0, c, full).max(axis=0)  # (y, x)
        mips.append(m if ax == 2 else m.T)  # rows along the seam
    band = (int(np.floor(lo[ax])) - c0, int(np.ceil(hi[ax])) - c0)
    return dict(
        mips=np.stack(mips),
        band=band,
        z=(z0, z0 + z_slab),
        along=(a0, a0 + L),
        across=(c0, c1),
        axis="x" if ax == 2 else "y",
        box=full,
    )


def jpeg_b64(im8, quality=90):
    from PIL import Image

    buf = io.BytesIO()
    Image.fromarray(im8).save(buf, format="JPEG", quality=quality)
    return "data:image/jpeg;base64," + base64.b64encode(buf.getvalue()).decode()


def contrast(mip):
    v = mip[mip > 0]
    return tuple(np.percentile(v, [0.5, 99.8])) if v.size else (0.0, 1.0)


def seam_figure(mip, band, label, clim=None, caption=None):
    """Full-resolution image (1:1 pixels, scrolls if wider than the page) with the
    overlap band marked by ticks above and below the image, not over the data."""
    lo, hi = clim or contrast(mip)
    im8 = (np.clip((mip - lo) / (hi - lo + 1e-9), 0, 1) * 255).astype(np.uint8)
    h, w = im8.shape
    t = 8
    ticks = "".join(
        f'<line x1="{x}" x2="{x}" y1="0" y2="{t - 1}" stroke="var(--series-2)" stroke-width="2"/>'
        f'<line x1="{x}" x2="{x}" y1="{h + t + 1}" y2="{h + 2 * t}" stroke="var(--series-2)" stroke-width="2"/>'
        for x in band
    )
    cap = f"<figcaption>{esc(caption)}</figcaption>" if caption else ""
    return (
        f"<figure class='seamimg'>{cap}<svg width='{w}' height='{h + 2 * t}' viewBox='0 0 {w} {h + 2 * t}' role='img' aria-label='{esc(label)}'>"
        f"<title>{esc(label)}</title>{ticks}<image href='{jpeg_b64(im8)}' x='0' y='{t}' width='{w}' height='{h}' style='image-rendering:pixelated'/></svg></figure>"
    )


def stage_fuser(inp, md, stains):
    """Fuses boxes of the output from the tiles at stage positions (no
    registration) and with registration, with multiview-stitcher as in the
    fusion step (same gains). None without the tile zarr."""
    tiles_zarr = getattr(inp, "tiles_zarr", None)
    if not tiles_zarr or not os.path.exists(tiles_zarr):
        return None
    import sys

    import dask.array as da

    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    from lib import fusion_inputs

    fusion_inputs.disable_cupy_clear()
    darr = da.from_zarr(tiles_zarr)
    tile_scale, _ = fusion_inputs.tile_gain_scaler(
        getattr(inp, "gains", None), darr.shape[2]
    )
    aff = np.load(inp.affines) if inp.affines and os.path.exists(inp.affines) else None
    names = list(getattr(inp, "tiles_channels", None) or stains)
    if len(names) != darr.shape[1]:
        names = [str(c) for c in range(darr.shape[1])]
    sims = fusion_inputs.build_sims(darr, md, aff, names, tile_scale)
    osp = fusion_inputs.fused_stack_properties(sims)
    origin = np.array([osp["origin"][d] for d in "zyx"], float)
    spacing = np.array([osp["spacing"][d] for d in "zyx"], float)

    def fuse(box, transform_key, channels=None):
        """box: ((z0, z1), (y0, y1), (x0, x1)) in fused voxels -> (c, z, y, x)"""
        o = origin + spacing * np.array([b[0] for b in box])
        shape = [b[1] - b[0] for b in box]
        use = sims if channels is None else [sim.sel(c=list(channels)) for sim in sims]
        return fusion_inputs.fuse_box(use, transform_key, o, spacing, shape)

    fuse.channels = names
    fuse.origin = origin
    return fuse


def ncc(a, b):
    a, b = a.astype(np.float64).ravel(), b.astype(np.float64).ravel()
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else float("nan")


def seams_section(inp, md, stains, sel_name, gq, opts):
    reader = FusedReader(inp.fused)
    sel_c = stains.index(sel_name) if sel_name in stains else 0
    length_px, margin_px, z_slab = (
        int(opts.get("length_px", 1024)),
        int(opts.get("margin_px", 200)),
        int(opts.get("z_slab", 32)),
    )
    overlaps, f_origin, spacing, inorm = seam_overlaps(md, inp.affines, gq, sel_name)
    if not overlaps:
        return ""
    # tissue threshold (log-Otsu) from a small pyramid level of the selected channel
    lv_small = next(
        (k for k, sz in enumerate(reader.sizes) if max(sz[1:]) <= 512),
        len(reader.sizes) - 1,
    )
    small = reader.read(lv_small, sel_c, [(0, n) for n in reader.sizes[lv_small]])
    thr = inorm.tissue_threshold(small[small > 0])  # zero = outside every tile
    lv = min(range(len(reader.factors)), key=lambda k: abs(reader.factors[k][1] - 8))
    for ov in overlaps:
        ov["sel_c"] = sel_c
        place_seam(reader, ov, f_origin, spacing, thr, lv, length_px, z_slab)
    seams = choose_seams(
        overlaps,
        int(opts.get("n", 8)),
        opts.get("pairs"),
        float(opts.get("min_tissue", 0.5)),
    )
    fuse = stage_fuser(inp, md, stains) if opts.get("unregistered", True) else None
    aff = np.load(inp.affines) if inp.affines and os.path.exists(inp.affines) else None
    out = [
        "<h2>Seams</h2><p class='sub'>Fused volume at full resolution (1 image pixel = 1 voxel) around the overlap of two "
        f"neighbouring tiles: maximum projection over {z_slab} z planes, placed where the overlap is most covered by tissue "
        f"({esc(sel_name)}). Per orientation, seams are spread from the median to the largest mismatch after the gains, among "
        f"overlaps that are at least {float(opts.get('min_tissue', 0.5)) * 100:.0f}% tissue. Orange ticks above and below mark the overlap; "
        "the seam runs vertically in every image. The chart is the mean intensity across the seam (fused output), divided by the channel's median."
        + (
            " Left: the same box fused from the tiles at their stage positions (no registration; same gains and blending), "
            "right: the fused output (registered); both with the same contrast."
            if fuse
            else ""
        )
        + "</p>"
    ]
    for ov in seams:
        sc = seam_crop(reader, ov, f_origin, spacing, length_px, margin_px, z_slab)
        neigh = (
            "side by side in x" if sc["axis"] == "x" else "stacked in y (image rotated)"
        )
        shift = ""
        if aff is not None:
            # registration: displacement of tile b relative to tile a (voxels, zyx)
            d = (
                aff[f"tile_{ov['b']}"][:3, 3] - aff[f"tile_{ov['a']}"][:3, 3]
            ) / spacing
            shift = f"; registration moved tile {ov['b']} by ({d[0]:+.1f}, {d[1]:+.1f}, {d[2]:+.1f}) voxels (z, y, x) relative to {ov['a']}"
        stage = check = None
        if fuse is not None:
            stage = fuse(sc["box"], "affine_metadata").max(axis=1)  # (c, y, x)
            if sc["axis"] == "y":
                stage = stage.transpose(0, 2, 1)
            # consistency check: the registration channel re-fused with
            # registration should reproduce the fused output
            name = sel_name if sel_name in fuse.channels else fuse.channels[0]
            reg = fuse(sc["box"], "affine_registered", [name]).max(axis=1)[0]
            if sc["axis"] == "y":
                reg = reg.T
            check = ncc(reg, sc["mips"][stains.index(name) if name in stains else 0])
        head = (
            f"<h3>tiles {ov['a']} – {ov['b']} ({neigh}): {esc(ov.get('why', ''))}</h3>"
            f"<div class='muted'>fused voxels z {sc['z'][0]}–{sc['z'][1]}, along the seam {sc['along'][0]}–{sc['along'][1]}, "
            f"across {sc['across'][0]}–{sc['across'][1]}; overlap {sc['band'][1] - sc['band'][0]} px wide, "
            f"{ov['tissue'] * 100:.0f}% tissue{esc(shift)}"
            + (
                f"; re-fused with registration vs output: NCC {check:.3f}"
                if check is not None
                else ""
            )
            + "</div>"
        )
        xs = np.arange(sc["mips"].shape[2])
        series = []
        for c in range(sc["mips"].shape[0]):
            colmean = sc["mips"][c].mean(axis=0)
            med = np.median(colmean[colmean > 0]) if (colmean > 0).any() else 1
            series.append(
                (stains[c] if c < len(stains) else str(c), colmean / (med or 1))
            )
        chart = (
            legend([n for n, _ in series]) if len(series) > 1 else ""
        ) + line_chart(
            xs,
            series,
            "px across the seam",
            "mean / median",
            width=720,
            height=180,
            band=sc["band"],
        )
        imgs = []
        for c in range(sc["mips"].shape[0]):
            name = stains[c] if c < len(stains) else str(c)
            clim = contrast(sc["mips"][c])
            figs = seam_figure(
                sc["mips"][c],
                sc["band"],
                f"tiles {ov['a']}–{ov['b']}, {name}, registered",
                clim,
                "registered (fused output)" if fuse else None,
            )
            if stage is not None and name in fuse.channels:
                figs = (
                    seam_figure(
                        stage[fuse.channels.index(name)],
                        sc["band"],
                        f"tiles {ov['a']}–{ov['b']}, {name}, stage positions",
                        clim,
                        "stage positions (no registration)",
                    )
                    + figs
                )
            imgs.append(
                f"<details{' open' if c == sel_c else ''}><summary>{esc(name)}</summary><div class='seampair'>{figs}</div></details>"
            )
        out.append(head + chart + "".join(imgs))
    return "".join(out)


# ---------------------------------------------------------------------------
# report
# ---------------------------------------------------------------------------


def types_ns(inp, **kw):
    import types

    d = dict(vars(inp))
    d.update(kw)
    return types.SimpleNamespace(**d)


def build(inp):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    div_cmap = LinearSegmentedColormap.from_list("div", [DIV_NEG, DIV_MID, DIV_POS])
    md = json.load(open(inp.metadata_json))
    stains = list(inp.stains)
    tiles, pos, nr, nc = tile_grid(md)
    title = inp.title
    parts = []
    cards = [("tiles", f"{len(tiles)} ({nr} × {nc})"), ("channels", ", ".join(stains))]

    # --- tile positions
    tp = md.get("tile_positions")
    if tp:
        overlap = [
            f"{k} {v:g} px" for k, v in tp["overlap_px"].items() if v is not None
        ]
        if overlap:
            cards.append(("tile overlap", ", ".join(overlap)))
        cards.append(("tile positions", tp["source"]))
        if tp["source"] == "ome-fallback":
            parts.append(
                "<h2>&#9888; Flag: tile positions from the OME metadata</h2><p class='sub'>"
                "import_blaze.positions_fallback is ome, and measurementInfo.txt could "
                f"not be used: {esc(tp['reason'])}. The OME metadata holds the planned "
                "grid, which can be wrong: check the seams and the size of the output.</p>"
            )

    # --- channel selection
    chan = (
        json.load(open(inp.channel_json))
        if inp.channel_json and os.path.exists(inp.channel_json)
        else None
    )
    if chan:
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
        parts.append(
            "<h2>Channel selection</h2><p class='sub'>Each channel is scored on the tile overlaps (stage positions): "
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

    # --- flatfield
    if inp.model_dirs:
        fl = []
        for d in inp.model_dirs:
            p = np.load(os.path.join(d, "profiles.npz"))
            fl.append(
                (p["flatfield"].astype(np.float32), p["darkfield"].astype(np.float32))
            )
        fig, axs = plt.subplots(1, len(fl), figsize=(2.2 * len(fl), 6.5), squeeze=False)
        vmin = min(f.min() for f, _ in fl)
        vmax = max(f.max() for f, _ in fl)
        span = max(1 - vmin, vmax - 1, 0.02)
        for k, (f, _) in enumerate(fl):
            im = axs[0, k].imshow(
                f, cmap=div_cmap, vmin=1 - span, vmax=1 + span, aspect="auto"
            )
            axs[0, k].set_title(stains[k] if k < len(stains) else str(k), fontsize=9)
            axs[0, k].set_xticks([])
            axs[0, k].set_yticks([])
        fig.colorbar(im, ax=axs[0, :].tolist(), shrink=0.6, label="flatfield")
        yprof = [(stains[k], f.mean(1)) for k, (f, _) in enumerate(fl)]
        xprof = [(stains[k], f.mean(0)) for k, (f, _) in enumerate(fl)]
        ny, nx = fl[0][0].shape
        ys = np.linspace(0, 1, ny)
        xsamp = np.linspace(0, 1, nx)
        idx_y = np.linspace(0, ny - 1, min(ny, 200)).astype(int)
        fit_info = []
        for k, d in enumerate(inp.model_dirs):
            fi = os.path.join(d, "fit_info.json")
            if os.path.exists(fi):
                j = json.load(open(fi))
                fit_info.append(
                    (
                        stains[k],
                        j.get("device"),
                        fmt(j.get("fit_time_s"), 1),
                        j.get("n_images"),
                        "×".join(map(str, j.get("fit_image_shape", []))),
                        "yes" if j.get("darkfield_fitted") else "no",
                        fmt(float(fl[k][0].min()), 3),
                        fmt(float(fl[k][0].max()), 3),
                    )
                )
        parts.append(
            "<h2>Flatfield (BaSiC)</h2><p class='sub'>Fitted flatfield per channel (1 = no correction; blue below, red above). "
            "Tiles are shown with their long axis vertical (the light-sheet direction).</p>"
            f"<div class='imgrow'><figure><img src='{png_b64(fig)}' alt='flatfields'/></figure></div>"
            + legend(stains)
            + "<h3>Profile along the tile's long axis (mean over x)</h3>"
            + line_chart(
                idx_y, [(n, p[idx_y]) for n, p in yprof], "y (px)", "flatfield"
            )
            + "<h3>Profile across the tile (mean over y)</h3>"
            + line_chart(
                np.arange(nx), [(n, p) for n, p in xprof], "x (px)", "flatfield"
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
                    fit_info,
                )
                if fit_info
                else ""
            )
        )
        plt.close(fig)

    # --- registration
    if inp.affines and os.path.exists(inp.affines):
        aff = np.load(inp.affines)
        sh = {t: aff[f"tile_{t}"][:3, 3] for t in tiles if f"tile_{t}" in aff}
        med = np.median(np.array(list(sh.values())), axis=0)
        mag = {t: float(np.linalg.norm(v - med)) for t, v in sh.items()}
        vmax = np.percentile(list(mag.values()), 98) or 1
        grid = grid_from(
            mag,
            pos,
            nr,
            nc,
            lambda t, v: f"tile {t}: correction {v:.1f} µm (z,y,x {', '.join(f'{x:.1f}' for x in sh[t] - med)})",
        )
        cards.append(
            (
                "registration correction (median)",
                f"{np.median(list(mag.values())):.1f} µm",
            )
        )
        parts.append(
            "<h2>Registration</h2><p class='sub'>Size of each tile's registration correction relative to the median "
            "(µm), on the tile grid (rows = stage Y, columns = stage X). Darker = larger correction.</p>"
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
        )

    # --- gains
    if inp.gains_qc and os.path.exists(inp.gains_qc):
        gq = json.load(open(inp.gains_qc))
        chans = list(gq["channels"])
        med_before = [
            gq["channels"][c]["median_abs_log_ratio_before"] * 100 for c in chans
        ]
        med_after = [
            gq["channels"][c]["median_abs_log_ratio_after"] * 100 for c in chans
        ]
        p90_before = [
            gq["channels"][c]["p90_abs_log_ratio_before"] * 100 for c in chans
        ]
        p90_after = [gq["channels"][c]["p90_abs_log_ratio_after"] * 100 for c in chans]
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
        cards.append(
            (
                "overlap mismatch (median, after)",
                ", ".join(f"{c} {m:.2f}%" for c, m in zip(chans, med_after)),
            )
        )
        parts.append(
            "<h2>Per-tile intensity gains</h2><p class='sub'>Mismatch between neighbouring tiles in their overlaps "
            "(median and 90th percentile of |log intensity ratio|, %) before and after the per-tile gains "
            f"(mode {esc(gq['mode'])}, tissue mask {esc(gq.get('mask', ''))}, {gq['n_pairs']} overlapping pairs).</p>"
            + legend(["before (median)", "after (median)"])
            + grouped_bars(chans, ["before", "after"], [med_before, med_after])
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
                        f"{a:.2f}%",
                        f"{b:.2f}%",
                        f"{p:.1f}%",
                        f"{q:.1f}%",
                        "–".join(f"{g:.2f}" for g in gq["channels"][c]["gain_range"]),
                    )
                    for c, a, b, p, q in zip(
                        chans, med_before, med_after, p90_before, p90_after
                    )
                ],
            )
            + "<p class='sub'>Relative brightness of each tile as measured on its overlaps (blue: dimmer, red: brighter than its "
            "neighbours; fusion divides by this).</p>" + "".join(maps)
        )

    # --- fused overview
    fused = inp.fused
    if fused and fused.endswith(".snakemake_touch"):  # zarr written in place
        fused = os.path.dirname(fused)
    if fused and os.path.exists(fused) and not fused.endswith(".zip"):
        mips, sp, orig = fused_overview(fused)
        figs = []
        for k, m in enumerate(mips):
            lo, hi = np.percentile(m[m > 0], [1, 99.7]) if (m > 0).any() else (0, 1)
            fig, ax = plt.subplots(figsize=(m.shape[1] / 110, m.shape[0] / 110))
            ax.imshow(np.clip((m - lo) / (hi - lo + 1e-9), 0, 1), cmap="gray")
            ax.set_axis_off()
            figs.append(
                f"<figure><img src='{png_b64(fig)}' alt='fused {esc(stains[k] if k < len(stains) else k)}'/><figcaption>{esc(stains[k] if k < len(stains) else k)}: max projection over z</figcaption></figure>"
            )
            plt.close(fig)
        parts.append(
            "<h2>Fused volume</h2><p class='sub'>Maximum projection over z at a coarse pyramid level.</p>"
            "<div class='imgrow'>" + "".join(figs) + "</div>"
        )

        # --- seams at full resolution
        seam_opts = dict(getattr(inp, "seam_opts", None) or {})
        if int(seam_opts.get("n", 4)) > 0 or seam_opts.get("pairs"):
            gq_all = (
                json.load(open(inp.gains_qc))
                if inp.gains_qc and os.path.exists(inp.gains_qc)
                else None
            )
            sel_name = chan["selected_name"] if chan else stains[0]
            parts.append(
                seams_section(
                    types_ns(inp, fused=fused), md, stains, sel_name, gq_all, seam_opts
                )
            )

    # --- timings
    rows = benchmark_rows(inp.benchmark_glob) if inp.benchmark_glob else []
    if rows:
        total = sum(r[1] for r in rows)
        cards.insert(0, ("total step time", f"{total / 3600:.2f} h"))
        parts.insert(
            0,
            "<h2>Step timings</h2><p class='sub'>Wall time per pipeline step (benchmark files).</p>"
            + hbar_chart(
                [
                    (
                        r[0],
                        r[1] / 60,
                        f"{r[0]}: {r[1] / 60:.1f} min, max RSS {r[2] / 1000:.1f} GB, mean load {r[3]:.1f} cores",
                    )
                    for r in rows
                ],
                unit=" min",
            )
            + details(
                "table",
                table(
                    ["step", "wall min", "max RSS GB", "mean busy cores"],
                    [
                        (r[0], fmt(r[1] / 60, 1), fmt(r[2] / 1000, 1), fmt(r[3], 1))
                        for r in rows
                    ],
                ),
            ),
        )

    head = (
        f"<h1>Stitching QC – {esc(title)}</h1><div class='muted'>generated {datetime.datetime.now():%Y-%m-%d %H:%M}</div>"
        "<div class='cards'>"
        + "".join(
            f"<div class='card'><div class='v'>{esc(v)}</div><div class='l'>{esc(l)}</div></div>"
            for l, v in cards
        )
        + "</div>"
    )
    settings = (
        details(
            "pipeline settings",
            "<pre style='font-size:12px;white-space:pre-wrap'>"
            + esc(json.dumps(inp.settings, indent=1, default=str))
            + "</pre>",
        )
        if inp.settings
        else ""
    )
    return (
        f"<!doctype html><html><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>"
        f"<title>Stitching QC – {esc(title)}</title><style>{CSS}</style></head><body><div class='viz-root'>{head}{settings}{''.join(parts)}</div></body></html>"
    )


if __name__ == "__main__" and "snakemake" in globals():
    import types

    sm = snakemake  # noqa: F821
    inp = types.SimpleNamespace(
        title=sm.params.title,
        stains=sm.params.stains,
        metadata_json=sm.input.metadata_json,
        channel_json=sm.input.get("channel_json"),
        model_dirs=list(sm.input.get("model_dirs", []) or []),
        affines=sm.input.get("affines"),
        gains_qc=sm.input.get("gains_qc"),
        fused=sm.input.get("fused"),
        benchmark_glob=sm.params.benchmark_glob,
        settings=sm.params.settings,
        seam_opts=sm.params.get("seam_opts", {}),
        tiles_zarr=sm.input.get("tiles_zarr"),
        gains=sm.input.get("gains"),
    )
    with open(sm.output.html, "w") as fp:
        fp.write(build(inp))
