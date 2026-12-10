"""Backend-independent stitching API.

A backend registers tiles (stage positions -> per-tile affines) and fuses them
into an OME-Zarr. It only sees a TileSet (lazy tile arrays, world origins,
spacing, channel names, optional intensity gains) and plain numpy affines, so a
different implementation (e.g. a compiled core) can replace multiview-stitcher
without touching the rest of the pipeline.

Geometry: world coordinates in micrometres, zyx. Voxel p of tile i is at
A_i @ (origin_i + spacing * p), with A_i the (4, 4) registration affine
(identity before registration).
"""

from __future__ import annotations

import abc
from dataclasses import dataclass, field
from typing import Callable

import numpy as np


@dataclass
class TileSet:
    data: object  # dask array (tile, c, z, y, x)
    origins: np.ndarray  # (n_tiles, 3) world origin, zyx (um)
    spacing: np.ndarray  # (3,) zyx (um)
    channels: list
    tile_scale: Callable | None = None  # i_tile -> float32 factors (c, z|1, 1, 1)

    @property
    def n_tiles(self) -> int:
        return int(self.data.shape[0])

    def tile(self, i: int, apply_gains: bool = True):
        """Tile i as a lazy (c, z, y, x) array, with intensity gains applied."""
        data = self.data[i]
        if self.tile_scale is None or not apply_gains:
            return data
        dtype = data.dtype
        scaled = data.astype(np.float32) * self.tile_scale(i)
        if np.issubdtype(dtype, np.integer):
            info = np.iinfo(dtype)
            scaled = scaled.round().clip(info.min, info.max)
        return scaled.astype(dtype)


@dataclass
class RegistrationResult:
    affines: np.ndarray  # (n_tiles, 4, 4)
    info: dict = field(default_factory=dict)


class StitchBackend(abc.ABC):
    name: str = "base"

    @abc.abstractmethod
    def register(
        self,
        tiles: TileSet,
        reg_channel: int,
        include: list,
        opts: dict,
    ) -> RegistrationResult:
        """Affines for all tiles; tiles with include[i] False get identity."""

    @abc.abstractmethod
    def fuse(
        self,
        tiles: TileSet,
        affines: np.ndarray,
        out_path: str,
        opts: dict,
        n_workers: int,
    ) -> dict:
        """Fuse into a multiscale OME-Zarr at out_path; returns run statistics."""


def gain_scaler(gains_npz, n_z: int):
    """tile_scale(i_tile) -> float32 factors (c, z or 1, 1, 1) from a tile gains
    npz (tile <- tile * exp(-log_gain[tile, channel, z])), or None."""
    if not gains_npz:
        return None
    gz = np.load(gains_npz)
    log_gains = gz["log_gains"]  # (tiles, channels, z_bins)
    gain_tiles = [int(t) for t in gz["tiles"]]
    zb = int(gz["z_bin_size"])
    centers = gz["z_bin_starts"] + zb / 2.0
    return _GainScaler(log_gains, gain_tiles, centers, n_z)


class _GainScaler:
    """Picklable (spawned workers get a copy)."""

    def __init__(self, log_gains, gain_tiles, centers, n_z):
        self.log_gains = np.asarray(log_gains)
        self.gain_tiles = list(gain_tiles)
        self.centers = np.asarray(centers, float)
        self.n_z = int(n_z)

    def __call__(self, i_tile):
        lg = self.log_gains[self.gain_tiles.index(int(i_tile))]  # (c, bins)
        if lg.shape[1] > 1:
            zz = np.arange(self.n_z)
            lg = np.stack(
                [np.interp(zz, self.centers, lg[c]) for c in range(lg.shape[0])]
            )
            f = np.exp(-lg)[:, :, None, None]
        else:
            f = np.exp(-lg[:, 0])[:, None, None, None]
        return f.astype(np.float32)


_BACKENDS: dict = {}


def register_backend(name: str, factory: Callable[[], StitchBackend]) -> None:
    _BACKENDS[name] = factory


def get_backend(name: str = "multiview-stitcher") -> StitchBackend:
    if name not in _BACKENDS:
        # built-in backends register themselves on import
        from . import mvstitcher  # noqa: F401
    if name not in _BACKENDS:
        raise ValueError(
            f"unknown stitching backend {name!r}; have {sorted(_BACKENDS)}"
        )
    return _BACKENDS[name]()
