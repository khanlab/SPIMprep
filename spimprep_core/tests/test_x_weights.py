"""Extra blending weights along x per tile (WORK/x_weights.npy)."""

import dask.array as da
import numpy as np

from spimprep_core.stitching.base import TileSet
from spimprep_core.stitching.translation import TranslationFuser


def fuse(x_weights, shift=0.0):
    # two tiles of 20 columns, 8 of them shared; values 100 and 200
    data = np.stack([np.full((1, 6, 6, 20), v, np.uint16) for v in (100, 200)])
    tiles = TileSet(
        data=da.from_array(data, chunks=(1, 1, 6, 6, 20)),
        origins=np.array([[0, 0, 0], [0, 0, 120.0 + shift]]),
        spacing=np.array([10.0, 10.0, 10.0]),
        channels=["a"],
    )
    f = TranslationFuser(
        tiles, None, "", [0, 0, 0], [6, 6, 32], [6, 6, 32], ["c"], x_weights=x_weights
    )
    return f.fuse_block(0, np.zeros(3, int), np.array([6, 6, 32]))[3, 3]


def test_ones_change_nothing():
    assert np.array_equal(fuse(None), fuse(np.ones((2, 20), np.float32)))


def test_picks_one_tile():
    w = np.ones((2, 20), np.float32)
    w[1, :8] = 0
    v = fuse(w)
    assert (v[1:19] == 100).all() and (v[20:31] == 200).all()
    w = np.ones((2, 20), np.float32)
    w[0, 12:] = 0
    v = fuse(w)
    assert (v[1:12] == 100).all() and (v[13:31] == 200).all()


def test_sub_voxel_shift():
    w = np.ones((2, 20), np.float32)
    w[1, :8] = 0
    v = fuse(w, shift=4.0)
    assert (v[1:19] == 100).all() and (v[22:31] == 200).all()


def test_weights_per_channel():
    w = np.ones((2, 20), np.float32)
    w[1, :8] = 0
    assert np.array_equal(fuse(w), fuse(w[None]))
