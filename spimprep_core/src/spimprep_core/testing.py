"""Test data: synthetic Blaze acquisitions and subsets of real ones.

python -m spimprep_core.testing synthetic OUT_DIR
python -m spimprep_core.testing subset SRC_DIR OUT_DIR --tiles-x 1 2 --tiles-y 20 21 --z 800 896
"""

from __future__ import annotations

import argparse
import re
import shutil
from itertools import product
from pathlib import Path

import numpy as np
import tifffile

from .io.blaze import ZSTACK_RE, read_ome_xml  # noqa: F401
from .io.measurement_info import MEASUREMENT_INFO

OME_TEMPLATE = """<?xml version="1.0" encoding="UTF-8"?><OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2008-02" xmlns:ca="http://www.openmicroscopy.org/Schemas/CA/2008-02"><Image ID="Image:0" Name="synthetic"><Pixels ID="Pixels:0" DimensionOrder="XYZCT" PixelType="uint16" BigEndian="false" SizeX="{nx}" SizeY="{ny}" SizeZ="{nz}" SizeT="1" SizeC="{nc}" PhysicalSizeX="{sx:.6f}" PhysicalSizeY="{sy:.6f}" PhysicalSizeZ="{sz:.6f}"><TiffData FirstC="0"/></Pixels><ca:CustomAttributes><TileConfiguration TileConfiguration="{tileconfig}"/></ca:CustomAttributes></Image></OME>"""


MEASUREMENT_INFO_TEMPLATE = """Measurement
\tMeasurement mode\tMulti Color Mosaic Acquisition

xyz-Table
\tZ\t
\t\tStart pos\t{z0:.2f} µm
\t\tEnd pos\t{z1:.2f} µm
\t\tNumber steps\t{nz}{sp}
{tiling}
Camera
\tROI left\t0 

Image sizes
\tBlaze X\t{nx} pixel
\tBlaze Y\t{ny} pixel
\txyz-Table Z\t{nz} pixel

Pixel sizes
\tBlaze X\t{sx:.2f} µm
\tBlaze Y\t{sy:.2f} µm
\txyz-Table Z\t{sz:.2f} µm
"""


def measurement_info_text(
    x, y, shape_zyx, spacing_zyx, overlap_px=(0, 0), overlap_first=False
) -> bytes:
    """A measurementInfo.txt as the acquisition software writes it. x, y: (start,
    end, steps). overlap_first: the layout of newer versions, with the Overlap
    block (indented by one tab less) before the X and Y blocks."""

    def axis(name, v):
        return (
            f"\t{name}\t\n\t\tStart pos\t{v[0]:.4f} µm\n"
            f"\t\tEnd pos\t{v[1]:.4f} µm\n\t\tNumber steps\t{v[2]} \n"
        )

    tab = "\t" if overlap_first else "\t\t"
    overlap = f"\tOverlap\t\n{tab}X\t{overlap_px[0]} px\n{tab}Y\t{overlap_px[1]} px\n"
    blocks = axis("X", x) + axis("Y", y)
    nz, ny, nx = shape_zyx
    sz, sy, sx = spacing_zyx
    text = MEASUREMENT_INFO_TEMPLATE.format(
        z0=0,
        z1=(nz - 1) * sz,
        tiling=overlap + blocks if overlap_first else blocks + overlap,
        nx=nx,
        ny=ny,
        nz=nz,
        sx=sx,
        sy=sy,
        sz=sz,
        sp=" ",
    )
    return text.replace("\n", "\r\n").encode("latin-1")


def blaze_name(prefix, tx, ty, c) -> str:
    return f"{prefix}_Blaze[{tx} x {ty}]_C{c}.ome.tif"


def write_stack(path, data: np.ndarray, description: str) -> None:
    """Uncompressed single-channel z-stack, one strip per plane, each page's IFD
    next to its data at a constant stride (the layout the fast reader expects,
    as ImSpector writes them), with the OME-XML in the first page."""
    data = np.ascontiguousarray(data, dtype=np.uint16)
    with tifffile.TiffWriter(str(path)) as tw:
        for z in range(data.shape[0]):
            tw.write(
                data[z],
                description=description.encode("utf-8") if z == 0 else None,
                metadata=None,
                photometric="minisblack",
                contiguous=False,
                rowsperstrip=data.shape[1],
            )


def write_blaze_dataset(
    out_dir, tiles: dict, stage_xy: dict, spacing_zyx, prefix="synth", ome_xy=None
):
    """tiles: {(tx, ty): array (c, z, y, x)}; stage_xy: {(tx, ty): (x, y)} in um,
    on a regular grid (written to measurementInfo.txt); ome_xy: the positions in
    the OME TileConfiguration, if others. tx/ty are two-digit strings."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    first = next(iter(tiles.values()))
    nc, nz, ny, nx = first.shape
    lines = ["3"]
    for (tx, ty), (x, y) in (ome_xy or stage_xy).items():
        for c in range(nc):
            lines.append(
                f"{blaze_name(prefix, tx, ty, f'{c:02d}')};;({x:.6f}, {y:.6f},{c})"
            )
    xml = OME_TEMPLATE.format(
        nx=nx,
        ny=ny,
        nz=nz,
        nc=nc,
        sx=spacing_zyx[2],
        sy=spacing_zyx[1],
        sz=spacing_zyx[0],
        tileconfig=" \n".join(lines) + " ",
    )
    for (tx, ty), arr in tiles.items():
        for c in range(nc):
            write_stack(out / blaze_name(prefix, tx, ty, f"{c:02d}"), arr[c], xml)
    first_row, last_row = min(stage_xy)[0], max(stage_xy)[0]
    cols = sorted(ty for tx, ty in stage_xy if tx == first_row)
    rows = sorted({tx for tx, _ in stage_xy})
    x0, y0 = stage_xy[(first_row, cols[0])]
    x1, y1 = stage_xy[(last_row, cols[-1])]
    (out / MEASUREMENT_INFO).write_bytes(
        # row 00 is at the end position in y
        measurement_info_text(
            (x0, x1, len(cols)), (y1, y0, len(rows)), (nz, ny, nx), spacing_zyx
        )
    )
    return out


# ---------------------------------------------------------------------------
# synthetic
# ---------------------------------------------------------------------------


def synthetic_volume(shape_zyx, n_channels=2, seed=0) -> np.ndarray:
    """Textured 'tissue' with bright spots (c, z, y, x), uint16, filling the
    volume (BaSiC needs varied content at every pixel of the tile to separate
    the flatfield from the image)."""
    from scipy import ndimage as ndi

    rng = np.random.default_rng(seed)
    out = []
    for c in range(n_channels):
        noise = rng.random(shape_zyx, dtype=np.float32)
        spots = ndi.gaussian_filter((noise > 0.995).astype(np.float32), 1.5) * 60
        texture = ndi.gaussian_filter(rng.random(shape_zyx, dtype=np.float32), 1.5)
        texture = (texture - texture.min()) / (np.ptp(texture) + 1e-6)
        vol = 600 + 900 * texture + 4000 * spots * (1 + c)
        vol += 20 * rng.standard_normal(shape_zyx)
        out.append(np.clip(vol, 0, 65535).astype(np.uint16))
    return np.stack(out)


def vignetting(ny, nx, strength=0.35) -> np.ndarray:
    """Flatfield-like profile (1 in the centre, 1 - strength at the x edges, a
    little in y), mean ~1."""
    y = np.linspace(-1, 1, ny)[:, None]
    x = np.linspace(-1, 1, nx)[None, :]
    f = (1 - strength * x**2) * (1 - 0.1 * y**2)
    return (f / f.mean()).astype(np.float32)


def make_synthetic_blaze(
    out_dir,
    grid=(2, 3),
    tile_shape=(40, 192, 160),
    overlap=0.2,
    spacing_zyx=(2.0, 1.0, 1.0),
    n_channels=2,
    jitter_um=2.5,
    flat_strength=0.35,
    seed=0,
    prefix="synth",
    overlap_px=None,
    ome_overlap_px=None,
) -> dict:
    """Write a tiled Blaze acquisition cut from a synthetic volume.

    The first tile index (tx) steps along world y, the second (ty) along world x,
    as on the Blaze. Stage positions (measurementInfo.txt) are a regular grid; the
    tiles are really up to jitter_um off it (whole pixels, inside the volume),
    and the grid's step is 0.3 px too large, so corrections are not whole pixels
    (jitter_um 0: neither).
    overlap_px: (y, x), instead of the fraction overlap; ome_overlap_px: (y, x)
    overlap of the positions in the OME metadata, if they are to be wrong.
    Returns ground truth: volume, true and stage tile origins (zyx um), flatfield.

    Keep jitter small relative to the tile step: multiview-stitcher's
    "keep_axis_aligned" pruning drops neighbour pairs whose centres are more
    than ~0.05 rad off a tile axis.
    """
    rng = np.random.default_rng(seed)
    nz, ny, nx = tile_shape
    sz, sy, sx = spacing_zyx
    n_tx, n_ty = grid
    if overlap_px is None:
        step_y = int(round(ny * (1 - overlap)))
        step_x = int(round(nx * (1 - overlap)))
    else:
        step_y, step_x = ny - int(overlap_px[0]), nx - int(overlap_px[1])
    vol_shape = (nz, step_y * (n_tx - 1) + ny, step_x * (n_ty - 1) + nx)
    vol = synthetic_volume(vol_shape, n_channels, seed)
    flat = vignetting(ny, nx, flat_strength)
    tiles, stage, true_origins, stage_origins = {}, {}, [], []
    ome = None if ome_overlap_px is None else {}
    for a, b in product(range(n_tx), range(n_ty)):
        tx, ty = f"{a:02d}", f"{b:02d}"
        grid_y, grid_x = a * step_y, b * step_x
        y0, x0 = grid_y, grid_x
        if (a, b) != (0, 0):
            dy, dx = np.rint(rng.uniform(-jitter_um, jitter_um, 2) / (sy, sx))
            y0 = int(np.clip(grid_y + dy, 0, vol_shape[1] - ny))
            x0 = int(np.clip(grid_x + dx, 0, vol_shape[2] - nx))
        data = vol[:, :, y0 : y0 + ny, x0 : x0 + nx].astype(np.float32) * flat
        tiles[(tx, ty)] = np.clip(data, 0, 65535).astype(np.uint16)
        true_o = np.array([0.0, y0 * sy, x0 * sx])
        err = 0.3 if jitter_um else 0.0
        o = np.array([0.0, (grid_y + a * err) * sy, (grid_x + b * err) * sx])
        # world origin (0, y, x) = (0, -stage_y, stage_x)
        stage[(tx, ty)] = (o[2], -o[1])
        if ome is not None:
            ome[(tx, ty)] = (
                b * (nx - ome_overlap_px[1]) * sx,
                -a * (ny - ome_overlap_px[0]) * sy,
            )
        true_origins.append(true_o)
        stage_origins.append(o)
    write_blaze_dataset(out_dir, tiles, stage, spacing_zyx, prefix, ome)
    return {
        "volume": vol,
        "flatfield": flat,
        "true_origins": np.array(true_origins),
        "stage_origins": np.array(stage_origins),
        "spacing": np.array(spacing_zyx, float),
    }


# ---------------------------------------------------------------------------
# subset of a real acquisition
# ---------------------------------------------------------------------------


def subset_blaze(src_dir, out_dir, tiles_x, tiles_y, z_range) -> Path:
    """Copy tiles (tiles_x x tiles_y) and planes z_range=(z0, z1) of a Blaze
    z-stack acquisition, with the OME-XML trimmed to match. measurementInfo.txt
    is copied as it is, for the whole acquisition: import the subset with the
    same --tiles-x and --tiles-y."""
    from .io.blaze_tif import BlazeTiff

    src, out = Path(src_dir), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    want = {(f"{int(a):02d}", f"{int(b):02d}") for a, b in product(tiles_x, tiles_y)}
    z0, z1 = int(z_range[0]), int(z_range[1])
    files = []
    for p in sorted(src.iterdir()):
        m = ZSTACK_RE.match(p.name)
        if m and (m["tilex"], m["tiley"]) in want:
            files.append(p)
    if not files:
        raise FileNotFoundError(f"no tiles {sorted(want)} in {src}")
    with tifffile.TiffFile(str(files[0]), _multifile=False) as tf:
        xml = tf.pages.first.description
    xml = re.sub(r'SizeZ="\d+"', f'SizeZ="{z1 - z0}"', xml, count=1)

    def keep_lines(m):
        lines = re.split(r"\s*\n", m.group(1))
        kept = [lines[0]] + [
            ln
            for ln in lines[1:]
            if (mm := re.search(r"Blaze\[(\d+) x (\d+)\]", ln))
            and (mm[1], mm[2]) in want
        ]
        return 'TileConfiguration="' + " \n".join(kept) + ' "'

    xml = re.sub(r'TileConfiguration="([^"]*)"', keep_lines, xml, count=1)
    for p in files:
        data = BlazeTiff(str(p)).read(z0, z1)
        write_stack(out / p.name, data, xml)
    if (src / MEASUREMENT_INFO).exists():
        shutil.copyfile(src / MEASUREMENT_INFO, out / MEASUREMENT_INFO)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m spimprep_core.testing")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("synthetic")
    p.add_argument("out_dir")
    p.add_argument("--grid", nargs=2, type=int, default=[2, 3])
    p = sub.add_parser("subset")
    p.add_argument("src_dir")
    p.add_argument("out_dir")
    p.add_argument("--tiles-x", nargs="+", type=int, required=True)
    p.add_argument("--tiles-y", nargs="+", type=int, required=True)
    p.add_argument("--z", nargs=2, type=int, required=True, metavar=("Z0", "Z1"))
    a = ap.parse_args(argv)
    if a.cmd == "synthetic":
        make_synthetic_blaze(a.out_dir, grid=tuple(a.grid))
    else:
        subset_blaze(a.src_dir, a.out_dir, a.tiles_x, a.tiles_y, a.z)


if __name__ == "__main__":
    main()
