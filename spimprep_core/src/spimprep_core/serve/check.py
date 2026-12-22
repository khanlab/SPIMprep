"""``POST /api/check``: will ``spimprep run`` accept this folder, and the disk it needs.

Uses the same reader as ``spimprep import`` (:func:`read_blaze_layout`). The disk
estimate is rough: it scales the uncompressed sizes by the compression measured
on a whole brain (188 tiles x 3 channels, 1.11 TB of tiles):

- work folder: raw.zarr was 0.43 x the tile bytes (flatcorr.zarr, written only
  with ``flatfield.write_corrected``, another 0.48 x); nothing when the source
  is on local storage (``import.mode`` auto, the default, reads it in place);
- output: the fused volume (bounding box of the tiles, all channels, uint16)
  as OME-Zarr with its pyramid was 0.45 x its level-0 bytes; as .ims 0.56 x.
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np

from ..io.measurement_info import SOURCE_OME
from .paths import free_bytes

WORK_RATIO = 0.45
FLATCORR_RATIO = 0.5
OUTPUT_RATIO = {"ome_zarr": 0.45, "imaris": 0.56}
SUFFIX_FORMAT = {".ome.zarr": "ome_zarr", ".zarr": "ome_zarr", ".ims": "imaris"}


def output_formats(output: str | None, formats) -> list[str]:
    if formats:
        return [f for f in formats if f in OUTPUT_RATIO] or ["ome_zarr"]
    if output:
        low = output.lower()
        for suf, fmt in SUFFIX_FORMAT.items():
            if low.endswith(suf):
                return [fmt]
    return ["ome_zarr"]


def estimate(
    layout, formats: list[str], write_corrected: bool = False, direct: bool = False
) -> dict:
    """Rough work and output bytes of a run on ``layout`` (direct: the source
    is read in place, no raw.zarr)."""
    shape = np.array(layout.shape_zyx, float)
    spacing = layout.spacing()
    tile_bytes = layout.n_tiles * layout.n_channels * float(np.prod(shape)) * 2
    origins = layout.origins()
    extent = origins.max(0) - origins.min(0) + shape * spacing
    fused_bytes = float(np.prod(np.ceil(extent / spacing))) * layout.n_channels * 2
    work = tile_bytes * (
        (0.0 if direct else WORK_RATIO) + (FLATCORR_RATIO if write_corrected else 0.0)
    )
    out = sum(fused_bytes * OUTPUT_RATIO[f] for f in formats)
    return {
        "work_bytes": int(work),
        "output_bytes": int(out),
        "tile_bytes": int(tile_bytes),
        "fused_bytes": int(fused_bytes),
    }


def check_acquisition(
    input_dir: str,
    output: str | None = None,
    work: str | None = None,
    formats=None,
    channels=None,
    allow_ome=False,
) -> dict:
    """The /api/check answer for a folder (already path-checked). allow_ome: as
    import.positions_fallback: ome."""
    from ..io.blaze import read_blaze_layout

    problems = []
    try:
        layout = read_blaze_layout(input_dir, channels=channels, allow_ome=allow_ome)
    except (OSError, ValueError, NotImplementedError, KeyError) as e:
        return {
            "ok": False,
            "acquisition": None,
            "problems": [{"level": "error", "text": str(e)}],
            "disk": None,
        }
    except Exception as e:  # noqa: BLE001 - a malformed OME-XML, ...
        return {
            "ok": False,
            "acquisition": None,
            "problems": [
                {"level": "error", "text": f"could not read the acquisition: {e!r}"}
            ],
            "disk": None,
        }

    positions = layout.extra["positions"]
    if positions["source"] == SOURCE_OME:
        problems.append(
            {
                "level": "warning",
                "text": "tile positions from the OME metadata, which can be wrong: "
                f"{positions['reason']}",
            }
        )
    src = Path(input_dir)
    nbytes = 0
    for t in layout.tiles:
        for f in t.files:
            try:
                nbytes += (src / f).stat().st_size
            except OSError:
                pass
    acquisition = {
        "prefix": layout.extra.get("prefix"),
        "tiles": [len(layout.extra["tiles_x"]), len(layout.extra["tiles_y"])],
        "n_tiles": layout.n_tiles,
        "channels": layout.channels,
        "channel_ids": layout.channel_ids,
        "shape_zyx": layout.shape_zyx,
        "spacing_zyx_um": layout.spacing_um_zyx,
        "pixel_type": layout.extra.get("pixel_type"),
        "overlap_px": positions["overlap_px"],
        "bytes": nbytes,
    }

    fmts = output_formats(output, formats)
    from ..steps.overlap import is_network_path

    # as import.mode auto (the default): in place when the source is local
    est = estimate(layout, fmts, direct=is_network_path(input_dir) is False)
    if output:
        out_dir = os.path.dirname(os.path.abspath(output))
        if os.path.exists(output):
            problems.append({"level": "error", "text": f"the output exists: {output}"})
    else:
        out_dir = str(src.parent)
    work_dir = os.path.abspath(work) if work else out_dir
    free_out = free_bytes(out_dir)
    free_work = free_bytes(work_dir)
    disk = {
        "work_bytes": est["work_bytes"],
        "output_bytes": est["output_bytes"],
        "formats": fmts,
        "free_bytes": free_out,
        "work_free_bytes": free_work,
    }
    same_disk = _same_device(out_dir, work_dir)
    need = [(work_dir, est["work_bytes"], free_work)]
    if same_disk:
        need = [(out_dir, est["work_bytes"] + est["output_bytes"], free_out)]
    else:
        need.append((out_dir, est["output_bytes"], free_out))
    for where, n, free in need:
        if free is not None and n > free:
            problems.append(
                {
                    "level": "warning",
                    "text": f"about {_gb(n)} needed in {where}, "
                    f"only {_gb(free)} free (rough estimate)",
                }
            )
    return {
        "ok": not any(p["level"] == "error" for p in problems),
        "acquisition": acquisition,
        "problems": problems,
        "disk": disk,
    }


def _same_device(a: str, b: str) -> bool:
    def dev(p):
        p = Path(p)
        for c in (p, *p.parents):
            try:
                return os.stat(c).st_dev
            except OSError:
                continue
        return None

    da, db = dev(a), dev(b)
    return da is not None and da == db


def _gb(n: float) -> str:
    return f"{n / 1e9:.0f} GB" if n >= 1e10 else f"{n / 1e9:.1f} GB"
