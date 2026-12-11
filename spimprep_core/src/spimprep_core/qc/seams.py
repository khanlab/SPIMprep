"""Seams: full-resolution crops of the fused image around tile-pair overlaps,
optionally next to the same box fused from the tiles at their stage positions
(no registration). Ported from the Snakemake pipeline's stitching QC report."""

from __future__ import annotations

import logging

import numpy as np

from .. import normalize as inorm
from .html import esc, jpeg_b64, legend, line_chart

log = logging.getLogger("spimprep")


class FusedReader:
    """Reads (channel, z, y, x) boxes from a fused OME-Zarr or .ims at a pyramid
    level; `factors[level]` is the downsampling of that level (zyx) vs level 0."""

    def __init__(self, path):
        self.path = str(path)
        if self.path.endswith(".ims"):
            import h5py

            self.f = h5py.File(self.path, "r")
            names = sorted(self.f["DataSet"], key=lambda k: int(k.split()[-1]))
            self.levels, sizes = [], []
            for lv in names:
                g = self.f[f"DataSet/{lv}/TimePoint 0"]
                ch = [g[f"Channel {c}"] for c in range(len(g))]
                sizes.append(
                    [
                        int(_ims_attr(ch[0].attrs[k]))
                        for k in ("ImageSizeZ", "ImageSizeY", "ImageSizeX")
                    ]
                )
                self.levels.append([c["Data"] for c in ch])
            self.n_ch = len(self.levels[0])
        else:
            import zarr

            grp = zarr.open_group(self.path, mode="r")
            attrs = dict(grp.attrs)
            ms = attrs.get("ome", attrs)["multiscales"][0]
            self.levels, sizes = [], []
            for ds in ms["datasets"]:
                if ds["path"] not in grp:  # levels may be missing (kept subset)
                    continue
                a = grp[ds["path"]]
                self.levels.append(a)
                sizes.append(list(a.shape[-3:]))
            self.n_ch = self.levels[0].shape[-4]
        self.full_shape = sizes[0]
        self.factors = [np.array(sizes[0], float) / np.array(sz, float) for sz in sizes]
        self.sizes = sizes

    def level_for(self, max_px: int) -> int:
        """Finest level whose y and x fit in max_px."""
        return next(
            (k for k, sz in enumerate(self.sizes) if max(sz[1:]) <= max_px),
            len(self.sizes) - 1,
        )

    def read(self, level, c, box):
        """box: ((z0, z1), (y0, y1), (x0, x1)) in this level's voxels; returns
        float32 (zero outside the volume)."""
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

    def mips(self, max_px=1100):
        """z maximum projection per channel at the finest level that fits."""
        lv = self.level_for(max_px)
        sz = self.sizes[lv]
        return [
            self.read(lv, c, [(0, n) for n in sz]).max(axis=0) for c in range(self.n_ch)
        ]


def _ims_attr(v):
    return b"".join(v).decode() if not isinstance(v, (str, bytes)) else v


def contrast(mip):
    v = mip[mip > 0]
    return tuple(np.percentile(v, [0.5, 99.8])) if v.size else (0.0, 1.0)


def ncc(a, b):
    a, b = a.astype(np.float64).ravel(), b.astype(np.float64).ravel()
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else float("nan")


# ---------------------------------------------------------------------------
# choosing and cutting seams
# ---------------------------------------------------------------------------


def registered_overlaps(q, mismatch_channel):
    """Face-neighbour overlaps at the registered positions (world boxes), with
    the overlap mismatch after gains of mismatch_channel (if measured)."""
    lay = q.layout
    sp, sh = lay.spacing(), lay.shape_zyx
    A = q.affines if q.affines is not None else [np.eye(4)] * lay.n_tiles
    boxes = inorm.tile_world_boxes(lay.origins(), sp, sh, A)
    mism = {}
    if q.gains:
        cq = q.gains["channels"].get(mismatch_channel) or next(
            iter(q.gains["channels"].values())
        )
        for (ta, tb), v in zip(q.gains["pairs"], cq.get("pair_log_ratio_after", [])):
            if v is not None:
                mism[(int(ta), int(tb))] = mism[(int(tb), int(ta))] = abs(v)
    out = []
    pairs = inorm.face_neighbours(
        inorm.pairwise_overlaps(boxes, np.array([0, 16, 16]) * sp), sp, sh[1:]
    )
    for i, j, (lo, hi) in pairs:
        ext = (hi - lo) / sp
        a, b = lay.tiles[i].index, lay.tiles[j].index
        out.append(
            dict(
                a=a,
                b=b,
                lo=lo,
                hi=hi,
                mism=mism.get((a, b)),
                axis=1 if ext[1] / sh[1] < ext[2] / sh[2] else 2,  # thin axis
            )
        )
    return out


def fused_origin(q):
    """World origin of the fused volume: union of the stage-position boxes."""
    lay = q.layout
    boxes = inorm.tile_world_boxes(
        lay.origins(), lay.spacing(), lay.shape_zyx, [np.eye(4)] * lay.n_tiles
    )
    return np.min([b[0] for b in boxes], axis=0)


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
    box = [
        (int(np.floor(lo[k] / f[k])), max(int(np.ceil(hi[k] / f[k])), 1))
        for k in range(3)
    ]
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
    iz, ia = np.unravel_index(np.argmax(sm), sm.shape) if sm.size else (0, 0)
    ov["tissue"] = float(sm[iz, ia]) if sm.size else 0.0
    ov["place"] = (lo[0] + (iz + 0.5) * f[0], lo[along] + (ia + 0.5) * f[along])


def seam_crop(reader, ov, f_origin, spacing, length_px=1024, margin_px=200, z_slab=32):
    """Max projection over a z slab of a full-resolution crop around one overlap:
    the overlap plus margin_px on each side across the seam, up to length_px
    along it. The seam runs vertically in the image (rows = along the seam)."""
    lo = (ov["lo"] - f_origin) / spacing
    hi = (ov["hi"] - f_origin) / spacing
    ax = ov["axis"]  # 1: tiles stacked in y (seam along x); 2: side by side in x
    along = 3 - ax
    zc, ac = ov["place"]
    L = int(max(1, min(length_px, hi[along] - lo[along])))
    a0 = int(np.clip(ac - L / 2, lo[along], max(lo[along], hi[along] - L)))
    z_slab = int(min(z_slab, reader.full_shape[0]))
    z0 = int(np.clip(zc - z_slab / 2, 0, reader.full_shape[0] - z_slab))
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


def stage_fuser(q, cfg):
    """fuse(box, registered, channels) -> (c, z, y, x) for a box of the fused
    volume (level-0 voxels), from the tile zarr through the stitching backend,
    with the same gains as the fusion. None without the tile zarr."""
    from ..stitching import get_backend
    from ..steps import gains as tile_gains
    from ..steps.flatfield import fusion_input
    from ..steps.register import tileset

    from pathlib import Path

    src = fusion_input(q.work, cfg)
    if not Path(src).exists():
        return None
    gains_npz = q.work / tile_gains.GAINS_NPZ
    use_gains = (cfg.get("intensity_normalization") or {}).get(
        "enabled", True
    ) and gains_npz.exists()
    tiles = tileset(q.work, cfg, q.layout, gains_npz if use_gains else None)
    backend = get_backend(
        (cfg.get("registration") or {}).get("backend", "multiview-stitcher")
    )
    origin = fused_origin(q)
    spacing = q.layout.spacing()
    affines = q.affines

    def fuse(box, registered=True):
        o = origin + spacing * np.array([b[0] for b in box])
        shape = [b[1] - b[0] for b in box]
        return backend.fuse_box(tiles, affines, o, spacing, shape, registered)

    return fuse


# ---------------------------------------------------------------------------
# section
# ---------------------------------------------------------------------------


def seams_section(q, reader, cfg) -> str:
    opts = dict(((cfg.get("qc") or {}).get("seams")) or {})
    n = int(opts.get("n", 8))
    if n <= 0 and not opts.get("pairs"):
        return ""
    stains = q.channels
    sel_name = q.selected_channel
    sel_c = stains.index(sel_name) if sel_name in stains else 0
    length_px = int(opts.get("length_px", 1024))
    margin_px = int(opts.get("margin_px", 200))
    z_slab = int(opts.get("z_slab", 32))
    min_tissue = float(opts.get("min_tissue", 0.5))
    overlaps = registered_overlaps(q, sel_name)
    if not overlaps:
        return ""
    f_origin, spacing = fused_origin(q), q.layout.spacing()
    lv_small = reader.level_for(512)
    small = reader.read(lv_small, sel_c, [(0, k) for k in reader.sizes[lv_small]])
    vals = small[small > 0]  # zero = outside every tile
    thr = inorm.tissue_threshold(vals) if vals.size else 0.0
    lv = min(range(len(reader.factors)), key=lambda k: abs(reader.factors[k][1] - 8))
    for ov in overlaps:
        ov["sel_c"] = sel_c
        place_seam(reader, ov, f_origin, spacing, thr, lv, length_px, z_slab)
    seams = choose_seams(overlaps, n, opts.get("pairs"), min_tissue)
    fuse = None
    if opts.get("unregistered", True):
        try:
            fuse = stage_fuser(q, cfg)
        except NotImplementedError:
            fuse = None
        if fuse is None:
            log.info("qc: no tile zarr, seams without the stage-position comparison")
    A = q.affines
    out = [
        "<h2 id='seams'>Seams</h2><p class='sub'>Fused image at full resolution (1 image pixel = 1 voxel) around the overlap of two "
        f"neighbouring tiles: maximum projection over {z_slab} z planes, placed where the overlap is most covered by tissue "
        f"({esc(sel_name)}). Per orientation, seams are spread from the median to the largest mismatch after the gains, among "
        f"overlaps that are at least {min_tissue * 100:.0f}% tissue. Orange ticks above and below mark the overlap; "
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
        if A is not None:
            d = (
                A[q.tile_pos(ov["b"])][:3, 3] - A[q.tile_pos(ov["a"])][:3, 3]
            ) / spacing
            shift = (
                f"; registration moved tile {ov['b']} by ({d[0]:+.1f}, {d[1]:+.1f}, "
                f"{d[2]:+.1f}) voxels (z, y, x) relative to {ov['a']}"
            )
        stage = check = None
        if fuse is not None:
            try:
                stage = fuse(sc["box"], registered=False).max(axis=1)  # (c, y, x)
                reg = fuse(sc["box"], registered=True).max(axis=1)
                if sc["axis"] == "y":
                    stage, reg = stage.transpose(0, 2, 1), reg.transpose(0, 2, 1)
                # consistency: re-fused with registration should match the output
                check = ncc(reg[sel_c], sc["mips"][sel_c])
            except Exception as e:  # noqa: BLE001
                log.warning("qc: stage-position fusion failed: %s", e)
                stage = check = None
        head = (
            f"<h3>tiles {ov['a']} – {ov['b']} ({neigh}): {esc(ov.get('why', ''))}</h3>"
            f"<div class='muted'>fused voxels z {sc['z'][0]}–{sc['z'][1]}, along the seam {sc['along'][0]}–{sc['along'][1]}, "
            f"across {sc['across'][0]}–{sc['across'][1]}; overlap {sc['band'][1] - sc['band'][0]} px wide, "
            f"{ov['tissue'] * 100:.0f}% tissue{esc(shift)}"
            + (
                f"; re-fused with registration vs output: NCC {check:.3f}"
                if check is not None and np.isfinite(check)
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
        chart = (legend([n for n, _ in series]) if len(series) > 1 else "") + (
            line_chart(
                xs,
                series,
                "px across the seam",
                "mean / median",
                width=720,
                height=180,
                band=sc["band"],
            )
            if len(xs) > 1
            else ""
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
                "registered (fused output)" if stage is not None else None,
            )
            if stage is not None:
                figs = (
                    seam_figure(
                        stage[c],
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
