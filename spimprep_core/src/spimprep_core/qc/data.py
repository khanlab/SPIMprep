"""Everything the QC reads from a work directory (all optional except the
layout), plus the tile-pair geometry shared by the checks and the report."""

from __future__ import annotations

import json
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import numpy as np

from .. import normalize as inorm
from ..layout import TileLayout


def _json(path: Path):
    try:
        return json.loads(path.read_text()) if path.exists() else None
    except ValueError:
        return None


@dataclass
class Overlap:
    """Face-neighbour overlap of tiles a and b (tile indices) at stage
    positions: world box lo/hi (zyx, um); axis 1 (tiles stacked in y) or 2
    (side by side in x) is the thin axis, across the seam."""

    a: int
    b: int
    lo: np.ndarray
    hi: np.ndarray
    axis: int

    @property
    def width_um(self) -> float:
        return float(self.hi[self.axis] - self.lo[self.axis])


class WorkQC:
    def __init__(self, work, fused=None):
        self.work = Path(work)
        self.qc_dir = self.work / "qc"
        self.layout = TileLayout.load(self.work)
        self.import_qc = _json(self.qc_dir / "import.json")
        self.channels_qc = _json(self.qc_dir / "channelscores.json")
        self.registration = _json(self.qc_dir / "registration.json")
        self.gains = _json(self.qc_dir / "tilegains.json")
        self.image_quality = _json(self.qc_dir / "imagequality.json")
        self.fusion = _json(self.qc_dir / "fusionstats.json")
        self.timings = _json(self.qc_dir / "timings.json") or {}
        self._fused = fused

    # ------------------------------------------------------------------
    @property
    def channels(self) -> list:
        return list(self.layout.channels)

    @property
    def selected_channel(self) -> str:
        if self.channels_qc:
            return self.channels_qc["selected_name"]
        if self.registration:
            return self.registration.get("registration_channel", self.channels[0])
        return self.channels[0]

    @cached_property
    def affines(self) -> np.ndarray | None:
        from ..steps.register import AFFINES_NPZ, load_affines

        p = self.work / AFFINES_NPZ
        return load_affines(p, self.layout.n_tiles) if p.exists() else None

    @property
    def fused_path(self) -> Path | None:
        """The fused image: given, else the OME-Zarr (preferred) or .ims the
        fuse step recorded."""
        if self._fused:
            return Path(self._fused)
        outs = (self.fusion or {}).get("outputs") or {}
        for fmt in ("ome_zarr", "imaris"):
            if outs.get(fmt) and Path(outs[fmt]).exists():
                return Path(outs[fmt])
        return None

    # ------------------------------------------------------------------
    @cached_property
    def grid(self) -> tuple[dict, int, int]:
        """Tile -> (row, col) on the stage grid (rows: stage y, cols: stage x),
        number of rows and columns."""
        o = self.layout.origins()
        ys, xs = np.round(o[:, 1], 1), np.round(o[:, 2], 1)
        # merge positions closer than a tenth of a tile (stage jitter)
        sp, sh = self.layout.spacing(), self.layout.shape_zyx
        rows = _cluster(ys, 0.1 * sh[1] * sp[1])
        cols = _cluster(xs, 0.1 * sh[2] * sp[2])
        pos = {
            t.index: (
                int(np.argmin(np.abs(rows - y))),
                int(np.argmin(np.abs(cols - x))),
            )
            for t, y, x in zip(self.layout.tiles, ys, xs)
        }
        return pos, len(rows), len(cols)

    @property
    def positions(self) -> dict:
        """Where the tile positions came from (io.measurement_info)."""
        return self.layout.extra.get("positions") or {}

    @cached_property
    def overlaps(self) -> list[Overlap]:
        """Face-neighbour overlaps at stage positions, narrow ones too. None
        of zero or negative width: axis_overlap_px has those."""
        lay = self.layout
        sp, sh = lay.spacing(), lay.shape_zyx
        boxes = inorm.tile_world_boxes(lay.origins(), sp, sh, [np.eye(4)] * lay.n_tiles)
        pairs = inorm.face_neighbours(
            inorm.pairwise_overlaps(boxes, np.array([0, 1, 1]) * sp), sp, sh[1:]
        )
        out = []
        for i, j, (lo, hi) in pairs:
            ext = (hi - lo) / sp
            axis = 1 if ext[1] / sh[1] < ext[2] / sh[2] else 2
            out.append(Overlap(lay.tiles[i].index, lay.tiles[j].index, lo, hi, axis))
        return out

    @cached_property
    def axis_overlap_px(self) -> dict:
        """{"x": px, "y": px}: smallest overlap of neighbouring tiles at the
        stage positions (negative: a gap); None with a single column or row."""
        pos, nr, nc = self.grid
        at = {rc: self.tile_pos(t) for t, rc in pos.items()}
        o, sp, sh = self.layout.origins(), self.layout.spacing(), self.layout.shape_zyx
        out = {}
        for name, ax, (dr, dc) in (("x", 2, (0, 1)), ("y", 1, (1, 0))):
            v = [
                sh[ax] - abs(o[at[(r + dr, c + dc)]][ax] - o[k][ax]) / sp[ax]
                for (r, c), k in at.items()
                if (r + dr, c + dc) in at
            ]
            out[name] = round(float(min(v)), 1) if v else None
        return out

    def tile_pos(self, index: int) -> int:
        """Position in the layout (= in the tile zarr) of a tile index."""
        return [t.index for t in self.layout.tiles].index(int(index))


def _cluster(values, tol) -> np.ndarray:
    """Sorted cluster centres of 1-D values (gaps larger than tol split)."""
    v = np.sort(np.asarray(values, float))
    groups = [[v[0]]]
    for x in v[1:]:
        if x - groups[-1][-1] > tol:
            groups.append([x])
        else:
            groups[-1].append(x)
    return np.array([np.mean(g) for g in groups])
