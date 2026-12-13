"""Faster reads before registration: the background check's sampled reads,
opening the source stacks in threads, registration pairs from bounding boxes."""

import numpy as np


def test_sampled_tile_means_match_dask(run_dirs, make_cfg):
    """The background check's sampled-plane reads give the same per-tile means
    as the whole-array dask reduction it replaces."""
    import dask

    from spimprep_core.steps import register
    from spimprep_core.steps.flatfield import tile_source

    work = run_dirs[0]
    src = tile_source(work, make_cfg())
    darr = src.dask()
    n_z = darr.shape[2]
    for c in range(darr.shape[1]):
        with dask.config.set(scheduler="threads"):
            ref = darr[:, c, :: max(1, n_z // 64)].mean(axis=(1, 2, 3)).compute()
        got = register.sampled_tile_means(src, c, n_workers=2)
        np.testing.assert_allclose(got, ref, rtol=1e-12)
    info = {}
    inc = register.tiles_with_sample(got, info)
    assert len(inc) == len(got) and len(info["tile_means"]) == len(got)


def test_open_stacks_threads(synthetic):
    from spimprep_core.steps.import_tiles import open_stacks

    src, _ = synthetic
    paths = {i: str(p) for i, p in enumerate(sorted(src.glob("*.ome.tif")))}
    one = open_stacks(paths, 1)
    many = open_stacks(paths, 4)
    assert list(many) == list(paths)
    for k in paths:
        assert many[k].path == one[k].path and many[k].shape == one[k].shape
        assert many[k].fast and many[k].stride == one[k].stride


def test_candidate_pairs_same_adjacency_graph():
    """Registration pairs from candidate_pairs give multiview-stitcher's own
    adjacency graph (edges, overlaps and order)."""
    import dask
    import dask.array as da
    from multiview_stitcher import msi_utils, mv_graph

    from spimprep_core.stitching import TileSet
    from spimprep_core.stitching.mvstitcher import (
        METADATA_KEY,
        _sim,
        candidate_pairs,
    )

    # 4 x 5 grid of long z-stacks with 10% overlap and some stage jitter
    shape, spacing = (200, 64, 32), np.array([4.0, 1.6, 1.6])
    rng = np.random.default_rng(3)
    origins = np.array(
        [
            [0.0, iy * 0.9 * 64 * 1.6, ix * 0.9 * 32 * 1.6]
            for iy in range(4)
            for ix in range(5)
        ]
    )
    origins[:, 1:] += rng.normal(0, 2, (len(origins), 2))
    data = da.zeros((len(origins), 1) + shape, np.uint16, chunks=(1, 1) + shape)
    ts = TileSet(data=data, origins=origins, spacing=spacing, channels=["a"])
    msims = [msi_utils.get_msim_from_sim(_sim(ts, i)) for i in range(len(origins))]
    pairs = candidate_pairs(msims, METADATA_KEY)
    with dask.config.set(scheduler="threads"):
        ref = mv_graph.build_view_adjacency_graph_from_msims(
            msims, transform_key=METADATA_KEY
        )
        got = mv_graph.build_view_adjacency_graph_from_msims(
            msims, transform_key=METADATA_KEY, pairs=pairs
        )
    assert ref.number_of_edges() > 0
    assert list(got.edges(data="overlap")) == list(ref.edges(data="overlap"))
    assert len(pairs) < len(origins) * (len(origins) - 1)  # far pairs skipped
