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
