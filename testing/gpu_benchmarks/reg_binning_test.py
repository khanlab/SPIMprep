import json, numpy as np, dask.array as da, dask, time, sys
from multiview_stitcher import registration, msi_utils, io
from multiview_stitcher import spatial_image_utils as si_utils

b = int(sys.argv[1])
Z = "/tmp/work/run/work/sub-as316f1/micr/sub-as316f1_sample-brain_acq-blaze4x_desc-flatcorr_SPIM.zarr"
md = json.load(
    open(
        "/tmp/work/run/bids/sub-as316f1/micr/sub-as316f1_sample-brain_acq-blaze4x_SPIM.json"
    )
)
darr = da.from_zarr(Z)
msims = []
for i in md["chunks"]:
    key = f"tile-{i}_chan-01_z-0000"
    sim = si_utils.get_sim_from_array(
        darr[i],
        dims=["c", "z", "y", "x"],
        scale={
            "z": md["physical_size_z"],
            "y": md["physical_size_y"],
            "x": md["physical_size_x"],
        },
        translation={
            "z": -md["lookup_tile_offset_z"][key],
            "y": -md["lookup_tile_offset_y"][key],
            "x": md["lookup_tile_offset_x"][key],
        },
        c_coords=["Abeta", "CD31", "Iba1"],
        transform_key=io.METADATA_TRANSFORM_KEY,
    )
    msims.append(msi_utils.get_msim_from_sim(sim))
t = time.time()
with dask.config.set(scheduler="threads"):
    r = registration.register(
        msims,
        reg_channel_index=1,
        transform_key="affine_metadata",
        new_transform_key="reg",
        pre_registration_pruning_method="keep_axis_aligned",
        post_registration_do_quality_filter=True,
        post_registration_quality_threshold=0.6,
        registration_binning={"z": b, "y": b, "x": b},
        return_dict=True,
        n_parallel_pairwise_regs=int(sys.argv[2]),
    )
dt = time.time() - t
ref = np.load(
    "/tmp/work/run/work/sub-as316f1/micr/sub-as316f1_sample-brain_acq-blaze4x_desc-mvstitchedflatcorr_affines.npz"
)
diffs = [
    np.abs(
        np.asarray(msi_utils.get_transform_from_msim(m, "reg")[0])[:3, 3]
        - ref[f"tile_{i}"][:3, 3]
    ).max()
    for i, m in enumerate(msims)
]
np.savez(
    f"/tmp/work/bench/affines_bin{b}.npz",
    **{
        f"tile_{i}": np.asarray(msi_utils.get_transform_from_msim(m, "reg")[0])
        for i, m in enumerate(msims)
    },
)
print(
    f"RESULT binning {b} n_par {sys.argv[2]}: {dt:.0f}s, max |t - t_bin2| = {max(diffs):.2f} um, median {np.median(diffs):.2f} um"
)
