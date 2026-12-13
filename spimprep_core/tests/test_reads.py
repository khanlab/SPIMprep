"""Read accounting (readstats), the background check's sampled reads and the
read benchmark."""

import json

import numpy as np

from spimprep_core import parallel, readstats
from spimprep_core.testing import write_stack


def test_chunk_bytes_counts_touched_chunks():
    shape, chunks = (2, 3, 100, 64, 64), (1, 1, 10, 32, 32)
    # one plane of one tile/channel: one z chunk, 2 x 2 y/x chunks
    assert readstats.chunk_bytes(
        (0, 1, slice(5, 6), slice(None), slice(None)), shape, chunks, 2
    ) == (10 * 64 * 64 * 2)
    # every 20th plane touches 5 of the 10 z chunks; a short last chunk counts
    # its real size
    sel = (slice(0, 1), slice(0, 1), slice(0, 100, 20), slice(0, 8), slice(40, 41))
    short = (2, 3, 100, 64, 56)  # x chunks of 32 and 24
    assert readstats.chunk_bytes(sel, short, chunks, 2) == 5 * 10 * 32 * 24 * 2
    assert readstats.chunk_bytes((0, 0, slice(3, 3)), shape, chunks, 2) == 0


def _read_planes(path, n):
    from spimprep_core.io.blaze_tif import BlazeTiff

    return BlazeTiff(path).read(0, n).nbytes


def test_readstats_counts_workers_and_steps(tmp_path, monkeypatch):
    data = np.arange(6 * 20 * 30, dtype=np.uint16).reshape(6, 20, 30)
    p = tmp_path / "x.ome.tif"
    write_stack(p, data, '<OME><Image><Pixels SizeZ="6"/></Image></OME>')
    d = tmp_path / "stats"
    monkeypatch.setenv(readstats.ENV, str(d))
    with readstats.step("a"):
        # in this process
        _read_planes(str(p), 2)
        # in pool workers (they write their counts when they exit)
        parallel.run_tasks(_read_planes, [(str(p), 3), (str(p), 4)], 2)
    with readstats.step("b"):
        _read_planes(str(p), 1)
    stats = readstats.load(d)
    plane = 20 * 30 * 2
    assert stats["a"]["tiff_read"][0] == 3
    # one read covers the planes and the IFDs between them
    assert stats["a"]["tiff_read"][1] >= (2 + 3 + 4) * plane
    assert stats["a"]["processes"] >= 2
    assert stats["b"]["tiff_read"][:2] == [1, plane]
    rows = readstats.summary_rows(stats)
    assert {r["step"] for r in rows} == {"a", "b"}
    assert readstats.main([str(d), "--json", str(tmp_path / "rows.json")]) == 0
    assert json.loads((tmp_path / "rows.json").read_text())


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


def test_read_bench_runs(synthetic, tmp_path):
    from spimprep_core.profiling import read_bench

    src, _ = synthetic
    out = tmp_path / "rb.json"
    rc = read_bench.main(
        [
            str(src),
            "--out",
            str(out),
            "--seconds",
            "0.2",
            "--max-gb",
            "0.001",
            "--readers",
            "1,2",
        ]
    )
    assert rc == 0
    rep = json.loads(out.read_text())
    tests = {r["test"] for r in rep["results"]}
    assert tests == {
        "open",
        "slab",
        "scaling",
        "random_plane",
        "rows",
        "strided",
        "warm",
    }
    assert all(r.get("gb_s", 1) > 0 for r in rep["results"])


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


def test_read_many_matches_getitem(run_dirs, make_cfg):
    """TileArray.read_many gives exactly the values of one __getitem__ per key
    (flatfield applied), for strided keys, int axes and empty keys, and decodes
    each chunk once."""
    from spimprep_core.steps.flatfield import tile_source

    work = run_dirs[0]
    a = tile_source(work, make_cfg()).open()
    _, n_c, n_z, n_y, n_x = a.shape
    rng = np.random.default_rng(1)
    keys = [
        (1, slice(None), slice(0, n_z, 2), slice(3, 40, 1), slice(0, n_x, 3)),
        (1, slice(None), slice(5, n_z + 7, 8), slice(n_y - 20, n_y), slice(1, 9, 4)),
        (1, 0, slice(9, 10), slice(None, None, 5), 7),
        (1, slice(None), slice(3, n_z, 20), slice(0, 16, 2), slice(0, n_x, 7)),
        (1, slice(1, 2), slice(30, 30), slice(None), slice(None)),  # empty
    ]
    for _ in range(6):
        z0, y0, x0 = (int(rng.integers(0, n // 2)) for n in (n_z, n_y, n_x))
        st = [int(v) for v in rng.integers(1, 5, 3)]
        keys.append(
            (
                1,
                slice(None),
                slice(z0, z0 + int(rng.integers(1, n_z)), st[0]),
                slice(y0, y0 + int(rng.integers(1, n_y)), st[1]),
                slice(x0, x0 + int(rng.integers(1, n_x)), st[2]),
            )
        )
    for z_block in (1, 8, 1000):
        got = a.read_many(keys, z_block=z_block)
        for k, g in zip(keys, got):
            ref = a[k]
            assert g.dtype == ref.dtype and g.shape == ref.shape, k
            np.testing.assert_array_equal(g, ref)
    try:
        a.read_many([keys[0], (0,) + keys[0][1:]])
    except ValueError:
        pass
    else:
        raise AssertionError("keys on two tiles must be refused")


def test_gains_same_as_per_pair_reads(run_dirs, make_cfg, monkeypatch):
    """Grouped overlap reads give the same tile gains as one read per sample."""
    from spimprep_core.layout import TileLayout
    from spimprep_core.steps import gains, register
    from spimprep_core.steps.flatfield import tile_source
    from spimprep_core.tiles import TileArray

    work = run_dirs[0]
    cfg = make_cfg(**{"workers": 1})
    src = tile_source(work, cfg)
    layout = TileLayout.load(work)
    aff = register.load_affines(work / register.AFFINES_NPZ, layout.n_tiles)
    new = gains.estimate_gains(src, layout, aff, cfg)
    monkeypatch.setattr(
        TileArray, "read_many", lambda self, keys, **kw: [self[k] for k in keys]
    )
    old = gains.estimate_gains(src, layout, aff, cfg)
    np.testing.assert_array_equal(new["log_gains"], old["log_gains"])
    assert new["qc"] == old["qc"]


def test_cached_tile_reader_units(tmp_path):
    """Reads through the chunk cache (requests spanning several cache units,
    ints, small caches that evict while serving a request) give the stored
    values; each unit is decoded once while the cache holds it."""
    import zarr

    from spimprep_core.stitching.base import (
        CachedTileReader,
        chunk_cache_stats,
        set_chunk_cache,
    )

    rng = np.random.default_rng(0)
    data = rng.integers(0, 4000, (2, 2, 40, 30, 20), dtype=np.uint16)
    path = tmp_path / "raw.zarr"
    arr = zarr.open_array(
        str(path), mode="w", shape=data.shape, chunks=(1, 1, 4, 16, 20), dtype="u2"
    )
    arr[:] = data
    reqs = [
        (1, slice(3, 29), slice(5, 30), slice(2, 19)),
        (0, 7, slice(None), slice(0, 20)),
        (slice(0, 2), slice(0, 40), 17, slice(3, 4)),
        (1, slice(0, 4), slice(0, 16), slice(None)),
        (1, slice(4, 5)),
    ]
    for mb in (0, 64, 0.003):  # 0.003 MB: about two units
        set_chunk_cache(mb)
        r = CachedTileReader(path, 1, data.shape[1:], data.dtype, chunks=(1, 4, 16, 20))
        for sl in reqs + reqs:
            np.testing.assert_array_equal(r[sl], data[1][sl])
        st = chunk_cache_stats()
        if mb == 64:
            # each of the 2 x 10 x 2 units decoded at most once
            assert st["misses"] <= 40 and st["hits"] > 0
    set_chunk_cache(0)


def test_fusion_task_boxes_cover_grid_in_sweep_order():
    from spimprep_core.stitching.mvstitcher import task_boxes

    grid = (2, 5, 3)
    for box, sweep in (((1, 1, 1), "y"), ((1, 2, 3), "x"), ((2, 4, 2), "y")):
        boxes = task_boxes(grid, box, sweep)
        cells = [k for b in boxes for k in b]
        assert sorted(cells) == list(np.ndindex(*grid))  # each cell once
        ax = "zyx".index(sweep)
        for b in boxes:
            assert len(b) <= int(np.prod(box))
            # the sweep axis is outermost: non-decreasing along the box
            assert [k[ax] for k in b] == sorted(k[ax] for k in b)
    assert task_boxes((1, 2, 2), (1, 2, 2), "x") == [
        [(0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)]
    ]
