"""Tile offsets of a Blaze acquisition for the metadata JSON: x and y from
measurementInfo.txt (lib/measurement_info.py), not from the OME metadata, which
holds the planned grid; and the tile pairs that overlap by too little to register."""

import re

import numpy as np

from lib.measurement_info import tile_positions

ZSTACK = (
    r"Blaze\[(?P<tilex>[0-9]+) x (?P<tiley>[0-9]+)\]_C(?P<channel>[0-9]+)"
    r".ome.tif;;\((?P<x>[^\s,]+),\s*(?P<y>[^\s,)]+)"
)
PER_PLANE = (
    r"Blaze\[(?P<tilex>[0-9]+) x (?P<tiley>[0-9]+)\]_C(?P<channel>[0-9]+)"
    r"_xyz-Table Z(?P<zslice>[0-9]+).ome.tif;;"
    r"\((?P<x>[^\s,]+),\s*(?P<y>[^\s,]+),(?:\S+,)?\s*(?P<z>[^\s,)]+)\)"
)


def allow_ome_positions(config):
    """import_blaze.positions_fallback: none (default) or ome."""
    v = config["import_blaze"].get("positions_fallback")
    if v in (None, False, "", "none"):
        return False
    if v == "ome":
        return True
    raise ValueError(f"import_blaze.positions_fallback: {v!r} (none or ome)")


def tile_offsets(
    ome_dict,
    read_info,
    is_zstack,
    tiles_x,
    tiles_y,
    found_x,
    found_y,
    channels,
    allow_ome=False,
):
    """The lookup_tile_offset_{x,y,z} maps and tile_positions (their source) of
    the metadata JSON. read_info: function returning the MeasurementInfo;
    tiles_*: wanted tile indices; found_*: all those of the files.

    Only z of per-plane files is taken from the OME metadata: the position of a
    plane within its tile."""
    pixels = ome_dict["OME"]["Image"]["Pixels"]
    custom = ome_dict["OME"]["Image"].get("ca:CustomAttributes") or {}
    text = (custom.get("TileConfiguration") or {}).get("@TileConfiguration", "")
    tiles = [(tx, ty) for tx in tiles_x for ty in tiles_y]
    chunk_of = {t: i for i, t in enumerate(tiles)}

    ome, plane_z = {}, {}
    for m in re.finditer(ZSTACK if is_zstack else PER_PLANE, text):
        tile = (m["tilex"], m["tiley"])
        if tile not in chunk_of:
            continue  # tile not in subset
        ome.setdefault(tile, (float(m["x"]), float(m["y"])))
        if not is_zstack:
            plane_z[(tile, m["channel"], m["zslice"])] = float(m["z"])
    if is_zstack:
        plane_z = {(t, c, "0000"): 0.0 for t in tiles for c in channels}

    positions, record = tile_positions(
        read_info,
        tiles,
        found_x,
        found_y,
        image_size_px=(int(pixels["@SizeX"]), int(pixels["@SizeY"])),
        pixel_size_um=(
            float(pixels["@PhysicalSizeX"]),
            float(pixels["@PhysicalSizeY"]),
        ),
        ome_positions=ome,
        subset_first=len(tiles_x) < len(found_x),
        subset_second=len(tiles_y) < len(found_y),
        allow_ome=allow_ome,
    )
    out = {f"lookup_tile_offset_{a}": {} for a in "xyz"}
    for (tile, channel, zslice), z in plane_z.items():
        key = f"tile-{chunk_of[tile]}_chan-{channel}_z-{zslice}"
        x, y = positions[tile]
        out["lookup_tile_offset_x"][key] = x
        out["lookup_tile_offset_y"][key] = y
        out["lookup_tile_offset_z"][key] = z
    out["tile_positions"] = record
    return out


def split_narrow_pairs(origins, spacing, shape_yx, min_overlap_px):
    """(wide, narrow) lists of the overlapping tile pairs (a, b), a < b; narrow
    ones overlap by less than min_overlap_px in-plane pixels in y or x."""
    pos = np.asarray(origins, float)[:, -2:] / np.asarray(spacing, float)[-2:]
    wide, narrow = [], []
    for a in range(len(pos)):
        for b in range(a + 1, len(pos)):
            overlap = (np.asarray(shape_yx, float) - np.abs(pos[a] - pos[b])).min()
            if overlap <= 0:
                continue
            (narrow if overlap < min_overlap_px - 1e-6 else wide).append((a, b))
    return wide, narrow
