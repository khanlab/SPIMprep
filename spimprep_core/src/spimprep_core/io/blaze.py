"""UltraMicroscope Blaze (ImSpector) tiled OME-TIFF z-stacks: tile layout from
the filenames, stage positions from measurementInfo.txt.

Files are named ``{prefix}_Blaze[{tilex} x {tiley}]_C{channel}.ome.tif``, one
single-channel z-stack per tile and channel. Stage positions (micrometres) come
from ``measurementInfo.txt`` next to the tiles (io.measurement_info). The
``TileConfiguration`` attribute in the OME-XML (one line per file:
``<filename>;;(x, y[, channel])``) and the files' own offsets hold the planned
grid, which is wrong in some scans (issue #137): they are only compared with the
positions used, or replace a missing measurementInfo.txt if that is allowed
explicitly (import.positions_fallback: ome).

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
from .measurement_info import (  # noqa: F401
    MEASUREMENT_INFO,
    read_measurement_info,
    tile_positions,
)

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


def allow_ome_positions(icfg: dict) -> bool:
    """import.positions_fallback: null / none (default) or ome."""
    v = icfg.get("positions_fallback")
    if v in (None, False, "", "none"):
        return False
    if v == "ome":
        return True
    raise ValueError(f"import.positions_fallback: {v!r} (none or ome)")


def read_configured_layout(src_dir, cfg: dict, info_dir=None) -> TileLayout:
    """read_blaze_layout with the settings of the import section."""
    icfg = cfg["import"]
    return read_blaze_layout(
        src_dir,
        channels=icfg.get("channels") or None,
        subset_tiles_x=icfg.get("subset_tiles_x") or None,
        subset_tiles_y=icfg.get("subset_tiles_y") or None,
        allow_ome=allow_ome_positions(icfg),
        info_dir=info_dir,
    )


def read_blaze_layout(
    src_dir,
    channels: list | None = None,
    subset_tiles_x: list | None = None,
    subset_tiles_y: list | None = None,
    allow_ome: bool = False,
    info_dir=None,
) -> TileLayout:
    """Tile layout of a Blaze acquisition folder (tiled z-stacks). Raises
    MeasurementInfoError if the tile positions can't be read from
    measurementInfo.txt, unless allow_ome (then: the OME positions).
    info_dir: folder with measurementInfo.txt, if not src_dir.
    extra["positions"] records the source, steps and overlaps."""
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
    found_x = sorted({p["tilex"] for p in parsed})
    found_y = sorted({p["tiley"] for p in parsed})
    tiles_x = _fmt_subset(subset_tiles_x, found_x)
    tiles_y = _fmt_subset(subset_tiles_y, found_y)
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
    custom = image.get("ca:CustomAttributes") or {}
    config_text = (custom.get("TileConfiguration") or {}).get("@TileConfiguration", "")
    ome_positions = {}
    for m in TILECONFIG_RE.finditer(config_text):
        nums = [float(v) for v in m.group("pos").split(",")]
        ome_positions.setdefault((m.group("tilex"), m.group("tiley")), nums[:2])
    grid = list(product(tiles_x, tiles_y))
    positions, record = tile_positions(
        lambda: read_measurement_info(info_dir or src),
        grid,
        found_x,
        found_y,
        image_size_px=(shape_zyx[2], shape_zyx[1]),
        pixel_size_um=(spacing[2], spacing[1]),
        ome_positions=ome_positions,
        subset_first=bool(subset_tiles_x),
        subset_second=bool(subset_tiles_y),
        allow_ome=allow_ome,
    )
    tiles = []
    for i, (tx, ty) in enumerate(grid):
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
            "positions": record,
        },
    )
