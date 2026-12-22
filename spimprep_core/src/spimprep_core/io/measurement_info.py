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

import re
from dataclasses import dataclass
from pathlib import Path

MEASUREMENT_INFO = "measurementInfo.txt"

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
        """Stage (x, y) of the tile named ``[tile_first x tile_second]``: the
        first index in the filenames steps along y, the second along x."""
        return self.x.position(tile_second), self.y.position(tile_first)

    def check_grid(self, tiles_first, tiles_second) -> None:
        """The tile indices in the filenames (before taking a subset) must be
        those of the tiling: a wrong number of steps gives a wrong step size."""
        for name, ax, found in (
            ("Y", self.y, tiles_first),
            ("X", self.x, tiles_second),
        ):
            found = sorted({int(t) for t in found})
            if found != list(range(ax.steps)):
                raise MeasurementInfoError(
                    f"{MEASUREMENT_INFO} has {ax.steps} tiling steps in {name}, but "
                    f"the files have {len(found)} tile indices "
                    f"({found[0]:02d} to {found[-1]:02d})"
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


def read_measurement_info(folder) -> MeasurementInfo:
    """measurementInfo.txt of a tile folder; MeasurementInfoError if it is
    missing or can't be parsed."""
    path = Path(folder) / MEASUREMENT_INFO
    try:
        data = path.read_bytes()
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
