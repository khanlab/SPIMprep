"""UltraMicroscope Blaze (ImSpector) tiled OME-TIFF z-stacks: tile layout from
the filenames and the OME-XML TileConfiguration of the first file.

Files are named ``{prefix}_Blaze[{tilex} x {tiley}]_C{channel}.ome.tif``, one
single-channel z-stack per tile and channel. Stage positions (micrometres) come
from the ``TileConfiguration`` custom attribute, one line per file:
``<filename>;;(x, y[, channel])``.

Conventions (those of the former Snakemake import, kept so outputs match): tiles are numbered over
product(tiles_x, tiles_y); the world origin of a tile is (z, y, x) =
(0, -stage_y, stage_x).
"""

from __future__ import annotations

import re
from itertools import product
from pathlib import Path

import tifffile
import xmltodict

from ..layout import Tile, TileLayout

# acquisition settings and stage positions, written by the microscope
MEASUREMENT_INFO = "measurementInfo.txt"

ZSTACK_RE = re.compile(
    r"^(?P<prefix>.+)_Blaze\[(?P<tilex>\d+) x (?P<tiley>\d+)\]_C(?P<channel>\d+)\.ome\.tif$"
)
PER_PLANE_RE = re.compile(r"_xyz-Table Z\d+\.ome\.tif$")
TILECONFIG_RE = re.compile(
    r"Blaze\[(?P<tilex>\d+) x (?P<tiley>\d+)\]_C(?P<channel>\d+)\.ome\.tif;;\((?P<pos>[^)]*)\)"
)


def _fmt_subset(values, available):
    if not values:
        return available
    want = {f"{int(v):02d}" for v in values}
    out = [t for t in available if t in want]
    if not out:
        raise ValueError(f"tile subset {sorted(want)} not in {available}")
    return out


def read_ome_xml(path) -> dict:
    """OME-XML of the first page only (avoids walking every IFD/file)."""
    with tifffile.TiffFile(str(path), _multifile=False) as tf:
        return xmltodict.parse(tf.pages.first.description)


def read_blaze_layout(
    src_dir,
    channels: list | None = None,
    subset_tiles_x: list | None = None,
    subset_tiles_y: list | None = None,
) -> TileLayout:
    """Tile layout of a Blaze acquisition folder (tiled z-stacks)."""
    src = Path(src_dir)
    names = sorted(p.name for p in src.iterdir() if p.name.endswith(".ome.tif"))
    if not names:
        raise FileNotFoundError(f"no .ome.tif files in {src}")
    if any(PER_PLANE_RE.search(n) for n in names):
        raise NotImplementedError(
            "Blaze per-plane files (..._xyz-Table Z####.ome.tif) are not supported "
            "by the standalone pipeline yet; only tiled z-stacks (one file per tile "
            "and channel)"
        )
    parsed = [m.groupdict() for n in names if (m := ZSTACK_RE.match(n))]
    if not parsed:
        raise ValueError(
            f"no files in {src} match {{prefix}}_Blaze[XX x YY]_CNN.ome.tif "
            "(single-tile acquisitions are not supported)"
        )
    prefixes = sorted({p["prefix"] for p in parsed})
    if len(prefixes) > 1:
        raise ValueError(f"several acquisitions (prefixes) in {src}: {prefixes}")
    prefix = prefixes[0]
    tiles_x = _fmt_subset(subset_tiles_x, sorted({p["tilex"] for p in parsed}))
    tiles_y = _fmt_subset(subset_tiles_y, sorted({p["tiley"] for p in parsed}))
    channel_ids = sorted({p["channel"] for p in parsed})

    def fname(tx, ty, c):
        return f"{prefix}_Blaze[{tx} x {ty}]_C{c}.ome.tif"

    missing = [
        fname(tx, ty, c)
        for tx, ty, c in product(tiles_x, tiles_y, channel_ids)
        if not (src / fname(tx, ty, c)).exists()
    ]
    if missing:
        raise FileNotFoundError(f"{len(missing)} tile files missing, e.g. {missing[0]}")

    ome = read_ome_xml(src / fname(tiles_x[0], tiles_y[0], channel_ids[0]))
    image = ome["OME"]["Image"]
    pixels = image["Pixels"]
    shape_zyx = [int(pixels["@SizeZ"]), int(pixels["@SizeY"]), int(pixels["@SizeX"])]
    spacing = [
        float(pixels["@PhysicalSizeZ"]),
        float(pixels["@PhysicalSizeY"]),
        float(pixels["@PhysicalSizeX"]),
    ]
    size_c = int(pixels["@SizeC"])
    if size_c != len(channel_ids):
        raise ValueError(f"OME SizeC={size_c} but found channels {channel_ids}")

    # stage positions, per tile (identical for all channels of a tile)
    custom = image.get("ca:CustomAttributes", {})
    config_text = custom.get("TileConfiguration", {}).get("@TileConfiguration", "")
    positions = {}
    for m in TILECONFIG_RE.finditer(config_text):
        nums = [float(v) for v in m.group("pos").split(",")]
        positions.setdefault((m.group("tilex"), m.group("tiley")), nums[:2])
    tiles = []
    for i, (tx, ty) in enumerate(product(tiles_x, tiles_y)):
        if (tx, ty) not in positions:
            raise ValueError(f"tile [{tx} x {ty}] not in the OME TileConfiguration")
        x, y = positions[(tx, ty)]
        tiles.append(
            Tile(
                index=i,
                grid=[tx, ty],
                origin_um=[0.0, -y, x],
                files=[fname(tx, ty, c) for c in channel_ids],
            )
        )

    if channels:
        channels = [str(c) for c in channels]
        if len(channels) != len(channel_ids):
            raise ValueError(
                f"{len(channels)} channel names given for {len(channel_ids)} channels"
            )
    else:
        channels = [f"C{c}" for c in channel_ids]

    return TileLayout(
        source_format="blaze",
        source_dir=str(src.resolve()),
        channels=channels,
        channel_ids=channel_ids,
        tiles=tiles,
        shape_zyx=shape_zyx,
        spacing_um_zyx=spacing,
        dtype="uint16",
        extra={
            "prefix": prefix,
            "tiles_x": tiles_x,
            "tiles_y": tiles_y,
            "pixel_type": pixels.get("@PixelType"),
        },
    )
