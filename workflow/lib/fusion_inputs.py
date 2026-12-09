"""Tile inputs for multiview-stitcher fusion: spatial images per tile (stage
translation, registration affine, optional per-tile intensity gains) and the
fused volume's stack properties. Shared by the fusion step and the stitching QC
report (which fuses small regions with and without registration).
"""

import numpy as np


def tile_gain_scaler(gains_npz, n_z):
    """Returns tile_scale(i_tile) -> float32 factors (c, z or 1, 1, 1) from an
    estimate_tile_gains npz (tile <- tile * exp(-log_gain[tile, channel, z])),
    or None without gains."""
    if not gains_npz:
        return None, None
    gz = np.load(gains_npz)
    log_gains = gz["log_gains"]  # (tiles, channels, z_bins)
    gain_tiles = [int(t) for t in gz["tiles"]]
    zb = int(gz["z_bin_size"])
    centers = gz["z_bin_starts"] + zb / 2.0
    zz = np.arange(n_z)

    def tile_scale(i_tile):
        lg = log_gains[gain_tiles.index(int(i_tile))]  # (c, bins)
        if lg.shape[1] > 1:
            lg = np.stack([np.interp(zz, centers, lg[c]) for c in range(lg.shape[0])])
            f = np.exp(-lg)[:, :, None, None]  # (c, z, 1, 1)
        else:
            f = np.exp(-lg[:, 0])[:, None, None, None]  # (c, 1, 1, 1)
        return f.astype(np.float32)

    info = (
        f"tile gains ({str(gz['mode'])}): range "
        f"{np.exp(-log_gains.max()):.3f}-{np.exp(-log_gains.min()):.3f}"
    )
    return tile_scale, info


def tile_data(darr, i_tile, tile_scale=None):
    """Tile i_tile of a (tile, c, z, y, x) dask array, with gains applied lazily."""
    data = darr[i_tile]
    if tile_scale is None:
        return data
    dtype = data.dtype
    scaled = data.astype(np.float32) * tile_scale(i_tile)
    if np.issubdtype(dtype, np.integer):
        info = np.iinfo(dtype)
        scaled = scaled.round().clip(info.min, info.max)
    return scaled.astype(dtype)


def tile_origin(metadata, i_tile):
    """World origin (z, y, x) of a tile from its stage position."""
    key = f"tile-{i_tile}_chan-{metadata['channels'][0]}_z-0000"
    return {
        "z": -metadata["lookup_tile_offset_z"][key],
        "y": -metadata["lookup_tile_offset_y"][key],
        "x": metadata["lookup_tile_offset_x"][key],
    }


def build_sims(darr, metadata, affines_npz, channels, tile_scale=None):
    """Spatial images per tile: stage translation (transform affine_metadata) and
    the registration affine (transform affine_registered; identity if
    affines_npz is None)."""
    from multiview_stitcher import io, param_utils
    from multiview_stitcher import spatial_image_utils as si_utils

    sims = []
    for i_tile in metadata["chunks"]:
        sim = si_utils.get_sim_from_array(
            tile_data(darr, i_tile, tile_scale),
            dims=["c", "z", "y", "x"],
            scale={
                "z": metadata["physical_size_z"],
                "y": metadata["physical_size_y"],
                "x": metadata["physical_size_x"],
            },
            translation=tile_origin(metadata, i_tile),
            c_coords=list(channels),
            transform_key=io.METADATA_TRANSFORM_KEY,
        )
        A = affines_npz[f"tile_{i_tile}"] if affines_npz is not None else np.eye(4)
        si_utils.set_sim_affine(
            sim, param_utils.affine_to_xaffine(A), transform_key="affine_registered"
        )
        sims.append(sim)
    return sims


def fused_stack_properties(sims):
    """Bounding box of the fused volume: union of the tiles at stage positions
    (affines without registration), at the tile spacing."""
    from multiview_stitcher import fusion
    from multiview_stitcher import spatial_image_utils as si_utils

    return fusion.calc_fusion_stack_properties(
        sims,
        params=[
            si_utils.get_affine_from_sim(s, transform_key="affine_metadata")
            for s in sims
        ],
        spacing=si_utils.get_spacing_from_sim(sims[0]),
        mode="union",
    )


def disable_cupy_clear():
    """multiview-stitcher (0.1.64) calls clear_cupy_memory() after every block
    whenever cupy is importable, even with backend='numpy'; without an allocated
    GPU that raises CUDARuntimeError. Only collect garbage instead."""
    import gc

    from multiview_stitcher import misc_utils
    from multiview_stitcher import weights as mvs_weights

    def _clear_memory_cpu():
        gc.collect()
        return False

    misc_utils.clear_cupy_memory = _clear_memory_cpu
    mvs_weights.clear_cupy_memory = _clear_memory_cpu


def fuse_box(sims, transform_key, origin_zyx, spacing_zyx, shape_zyx):
    """Fuse one box of the output (world origin, spacing, shape; zyx) on the CPU
    and return it as a numpy array (c, z, y, x). Only tiles overlapping the box
    are read."""
    import dask
    from multiview_stitcher import fusion

    dims = ("z", "y", "x")
    osp = {
        "spacing": {d: float(v) for d, v in zip(dims, spacing_zyx)},
        "origin": {d: float(v) for d, v in zip(dims, origin_zyx)},
        "shape": {d: int(v) for d, v in zip(dims, shape_zyx)},
    }
    out = fusion.fuse(
        sims,
        transform_key=transform_key,
        output_stack_properties=osp,
        output_chunksize={d: int(v) for d, v in zip(dims, shape_zyx)},
        backend="numpy",
    )
    with dask.config.set(scheduler="threads"):
        arr = np.asarray(out.data.compute())
    return arr.reshape((-1,) + tuple(int(v) for v in shape_zyx))
