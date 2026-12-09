"""Tile layout: the contract between import and the processing steps.

Everything after import only needs this (and the tile zarr): channel names, tile
world origins, voxel spacing and tile shape. World coordinates are micrometres,
axis order zyx; a voxel index p of tile i is at world origin_i + spacing * p
(before registration).
"""

from __future__ import annotations

import json
import os
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

LAYOUT_JSON = "layout.json"


@dataclass
class Tile:
    index: int
    grid: list  # tile indices as in the filenames, e.g. ["00", "01"]
    origin_um: list  # zyx world origin
    files: list = field(default_factory=list)  # one file per channel (relative)


@dataclass
class TileLayout:
    source_format: str
    source_dir: str
    channels: list  # stain names
    channel_ids: list  # ids as in filenames, e.g. ["00", "01"]
    tiles: list  # list[Tile]
    shape_zyx: list
    spacing_um_zyx: list
    dtype: str = "uint16"
    extra: dict = field(default_factory=dict)

    # ------------------------------------------------------------------
    @property
    def n_tiles(self) -> int:
        return len(self.tiles)

    @property
    def n_channels(self) -> int:
        return len(self.channels)

    def origins(self) -> np.ndarray:
        return np.array([t.origin_um for t in self.tiles], float)

    def spacing(self) -> np.ndarray:
        return np.array(self.spacing_um_zyx, float)

    def channel_index(self, sel) -> int:
        """Channel index from an int, a digit string or a stain name / id."""
        if isinstance(sel, (int, np.integer)):
            return int(sel)
        s = str(sel)
        if s in self.channels:
            return self.channels.index(s)
        if s in self.channel_ids:
            return self.channel_ids.index(s)
        if s.isdigit():
            return int(s)
        raise ValueError(f"unknown channel {sel!r}; channels are {self.channels}")

    # ------------------------------------------------------------------
    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "TileLayout":
        d = dict(d)
        d["tiles"] = [Tile(**t) for t in d["tiles"]]
        return cls(**d)

    def save(self, path: str | os.PathLike) -> None:
        path = Path(path)
        if path.is_dir() or path.suffix != ".json":
            path = path / LAYOUT_JSON
        path.write_text(json.dumps(self.to_dict(), indent=1))

    @classmethod
    def load(cls, path: str | os.PathLike) -> "TileLayout":
        path = Path(path)
        if path.is_dir():
            path = path / LAYOUT_JSON
        return cls.from_dict(json.loads(path.read_text()))
