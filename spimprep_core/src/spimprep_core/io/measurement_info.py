"""measurementInfo.txt: the acquisition settings and stage positions the
acquisition software writes next to the tiles. The tile positions come from
here: the OME metadata of the tiles holds the planned grid, which differs from
the real stage positions in some scans.

The file is latin-1 text with CRLF line ends, tab-indented:

  xyz-Table
          X
                  Start pos	-16802.26 µm
                  End pos	-3138.02 µm
                  Number steps	32

The X and Y blocks come before or after the ``Overlap`` block, depending on the
version of the acquisition software, so entries are looked up by their path.

Only the standard library is used: the Snakemake pipeline has a copy of this
file (workflow/lib/measurement_info.py; a test checks that they are the same).
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger("spimprep")

MEASUREMENT_INFO = "measurementInfo.txt"
SOURCE_INFO = "measurementInfo"
SOURCE_OME = "ome-fallback"
# the two sources agree to ~1 um in a normal scan
OME_TOLERANCE_UM = 5.0

_NUMBER = re.compile(r"\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)")


class MeasurementInfoError(ValueError):
    """measurementInfo.txt is missing, incomplete or doesn't match the tiles."""


@dataclass(frozen=True)
class AxisTiling:
    """Stage positions of the tiles along one axis (um)."""

    start: float
    end: float
    steps: int

    @property
    def step(self) -> float:
        """Signed distance between neighbouring tiles (0 for a single one)."""
        return (self.end - self.start) / (self.steps - 1) if self.steps > 1 else 0.0

    def position(self, i: int) -> float:
        if not 0 <= int(i) < self.steps:
            raise MeasurementInfoError(
                f"tile index {int(i)} is outside the {self.steps} tiling steps of "
                f"{MEASUREMENT_INFO}"
            )
        return self.start + int(i) * self.step


@dataclass(frozen=True)
class MeasurementInfo:
    x: AxisTiling
    y: AxisTiling
    # (x, y), None where the file has no such entry; for checks only (the pixel
    # size is rounded to 0.01 um)
    image_size_px: tuple
    pixel_size_um: tuple

    def stage_xy(self, tile_first: int, tile_second: int) -> tuple:
        """Stage (x, y) of the tile named ``[tile_first x tile_second]``. The
        second index in the filenames steps along x, from Start pos; the first
        steps along y from End pos down to Start pos (so rows go up in world y =
        -stage y). Checked on 71 scans, and in the pixels of one."""
        if not 0 <= int(tile_first) < self.y.steps:
            self.y.position(tile_first)  # raises
        return (
            self.x.position(tile_second),
            self.y.position(self.y.steps - 1 - int(tile_first)),
        )

    def check_grid(
        self, tiles_first, tiles_second, subset_first=False, subset_second=False
    ) -> None:
        """The tile indices of the files must be those of the tiling: a wrong
        number of steps gives a wrong step size. subset_*: only some tiles of
        that axis were asked for, so the folder may have fewer."""
        for name, ax, found, subset in (
            ("Y", self.y, tiles_first, subset_first),
            ("X", self.x, tiles_second, subset_second),
        ):
            found = sorted({int(t) for t in found})
            want = set(range(ax.steps))
            if set(found) - want or (not subset and set(found) != want):
                raise MeasurementInfoError(
                    f"{MEASUREMENT_INFO} has {ax.steps} tiling steps in {name}, but "
                    f"the files have {len(found)} tile indices "
                    f"({found[0]:02d} to {found[-1]:02d})"
                )

    def check_image_size(self, nx: int, ny: int) -> None:
        for name, want, n in zip("XY", self.image_size_px, (nx, ny)):
            if want is not None and want != int(n):
                raise MeasurementInfoError(
                    f"{MEASUREMENT_INFO} has {want} pixels in {name}, but the tiles "
                    f"have {n}: is it from another acquisition?"
                )


def _entries(text: str) -> dict:
    """{("xyz-Table", "X", "Start pos"): "-16802.26 µm", ...}; the first entry
    wins where a path is repeated."""
    out: dict = {}
    path: list = []
    for line in text.replace("\r", "\n").split("\n"):
        if not line.strip():
            continue
        depth = len(line) - len(line.lstrip("\t"))
        key, _, value = line[depth:].partition("\t")
        path = path[:depth] + [key.strip()]
        out.setdefault(tuple(path), value.strip())
    return out


def _number(entries: dict, *path) -> float:
    if path not in entries:
        raise MeasurementInfoError(f"no entry {' / '.join(path)!r}")
    m = _NUMBER.match(entries[path])
    if m is None:
        raise MeasurementInfoError(
            f"{' / '.join(path)!r} is not a number: {entries[path]!r}"
        )
    return float(m.group(1))


def _optional(entries: dict, *path) -> float | None:
    try:
        return _number(entries, *path)
    except MeasurementInfoError:
        return None


def _tiling(entries: dict, axis: str) -> AxisTiling:
    start, end, steps = (
        _number(entries, "xyz-Table", axis, k)
        for k in ("Start pos", "End pos", "Number steps")
    )
    if steps < 1 or steps != int(steps):
        raise MeasurementInfoError(f"{axis} tiling: {steps:g} steps")
    if steps > 1 and start == end:
        raise MeasurementInfoError(
            f"{axis} tiling: {steps:g} steps, all at the same position"
        )
    if start > end:
        # never seen (159 scans); which end tile 00 is at would be a guess
        raise MeasurementInfoError(
            f"{axis} tiling runs from {start:g} down to {end:g} um; the order of the "
            "tiles in such a scan is not known"
        )
    return AxisTiling(start, end, int(steps))


def parse_measurement_info(text: str) -> MeasurementInfo:
    entries = _entries(text)
    size = tuple(_optional(entries, "Image sizes", f"Blaze {a}") for a in "XY")
    pixel = tuple(_optional(entries, "Pixel sizes", f"Blaze {a}") for a in "XY")
    return MeasurementInfo(
        x=_tiling(entries, "X"),
        y=_tiling(entries, "Y"),
        image_size_px=tuple(None if v is None else int(v) for v in size),
        pixel_size_um=tuple(None if v is None else abs(v) for v in pixel),
    )


def read_measurement_info(folder, read_bytes=None) -> MeasurementInfo:
    """measurementInfo.txt of a tile folder; MeasurementInfoError if it is
    missing or can't be parsed. read_bytes: function reading a path, for a
    folder in cloud storage."""
    path = f"{str(folder).rstrip('/')}/{MEASUREMENT_INFO}"
    try:
        data = read_bytes(path) if read_bytes else Path(path).read_bytes()
    except FileNotFoundError:
        raise MeasurementInfoError(
            f"no {MEASUREMENT_INFO} in {folder}; the tile positions are read from it"
        ) from None
    try:
        return parse_measurement_info(data.decode("latin-1"))
    except MeasurementInfoError as e:
        raise MeasurementInfoError(
            f"can't read the tile positions from {path}: {e}"
        ) from None


def _steps(positions: dict) -> dict:
    """Largest distance (um) between neighbouring tiles along x and y, from
    {(first, second): (x, y)}; None for an axis with a single position."""
    out = {}
    for name, k, axis in (("x", 0, 1), ("y", 1, 0)):
        lines: dict = {}
        for tile, xy in positions.items():
            lines.setdefault(int(tile[1 - axis]), []).append((int(tile[axis]), xy[k]))
        d = [
            abs(p1 - p0) / (i1 - i0)
            for line in lines.values()
            for (i0, p0), (i1, p1) in zip(sorted(line), sorted(line)[1:])
        ]
        out[name] = max(d) if d else None
    return out


def _rounded(d: dict, nd=2) -> dict:
    return {k: None if v is None else round(v, nd) for k, v in d.items()}


def tile_positions(
    read,
    tiles,
    found_first,
    found_second,
    image_size_px,
    pixel_size_um,
    ome_positions: dict,
    subset_first: bool = False,
    subset_second: bool = False,
    allow_ome: bool = False,
) -> tuple:
    """Stage (x, y) of every tile and a record of where they come from.

    read: function returning the MeasurementInfo (raising MeasurementInfoError);
    tiles: (first, second) filename indices of the wanted tiles; found_*: all
    indices in the folder; image_size_px, pixel_size_um: (x, y), of the tiles;
    ome_positions: {(first, second): (x, y)} from the OME TileConfiguration,
    used only with allow_ome, if measurementInfo.txt can't be. Otherwise they
    are compared with the positions used, for the record.

    Returns ({(first, second): (x, y)}, record)."""
    tiles = [tuple(t) for t in tiles]
    ome = {t: tuple(ome_positions[t]) for t in tiles if t in ome_positions}
    record = {"source": SOURCE_INFO, "reason": None, "tiling": None}
    try:
        info = read()
        info.check_grid(found_first, found_second, subset_first, subset_second)
        info.check_image_size(*image_size_px)
        used = {t: info.stage_xy(int(t[0]), int(t[1])) for t in tiles}
        record["tiling"] = {
            name: {
                "start_um": ax.start,
                "end_um": ax.end,
                "steps": ax.steps,
                "step_um": round(ax.step, 3),
            }
            for name, ax in (("x", info.x), ("y", info.y))
        }
    except MeasurementInfoError as e:
        if not allow_ome:
            raise MeasurementInfoError(
                f"{e}. The tile positions in the OME metadata are the planned ones "
                "and can be wrong; to use them anyway: --allow-ome-positions "
                "(config positions_fallback: ome)"
            ) from None
        if len(ome) < len(tiles):
            missing = next(t for t in tiles if t not in ome)
            raise MeasurementInfoError(
                f"{e}; and tile [{missing[0]} x {missing[1]}] is not in the OME "
                "TileConfiguration either"
            ) from None
        used = ome
        record.update(source=SOURCE_OME, reason=str(e))

    size = {"x": image_size_px[0], "y": image_size_px[1]}
    pixel = {"x": pixel_size_um[0], "y": pixel_size_um[1]}
    step = _steps(used)
    overlap = {
        k: None if v is None else size[k] * pixel[k] - v for k, v in step.items()
    }
    record["step_um"] = _rounded(step)
    record["overlap_um"] = _rounded(overlap)
    record["overlap_px"] = _rounded(
        {k: None if v is None else v / pixel[k] for k, v in overlap.items()}, 1
    )
    record["ome"] = None
    if ome:
        diff = max(
            max(abs(a - b) for a, b in zip(used[t], xy)) for t, xy in ome.items()
        )
        record["ome"] = {
            "step_um": _rounded(_steps(ome)),
            "max_difference_um": round(diff, 2),
        }
        if diff > OME_TOLERANCE_UM:
            log.warning(
                "the OME metadata has other tile positions than %s (up to %.0f um; "
                "steps %s instead of %s um); using %s",
                MEASUREMENT_INFO,
                diff,
                record["ome"]["step_um"],
                record["step_um"],
                MEASUREMENT_INFO,
            )
    warn_fallback(record)
    return used, record


def warn_fallback(record: dict | None) -> bool:
    """Log a prominent warning if the positions are the OME ones."""
    if (record or {}).get("source") != SOURCE_OME:
        return False
    bar = "!" * 72
    log.warning(
        "%s\nTILE POSITIONS ARE FROM THE OME METADATA (--allow-ome-positions), which "
        "can be wrong:\nthe planned grid, not the real stage positions. Check the "
        "tile seams and the size of\nthe output. Reason: %s\n%s",
        bar,
        record.get("reason"),
        bar,
    )
    return True
