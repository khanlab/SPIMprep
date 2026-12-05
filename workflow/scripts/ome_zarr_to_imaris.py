"""Snakemake wrapper for lib.ims_writer.zarr_to_ims (fused OME-Zarr -> .ims)."""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from lib.ims_writer import zarr_to_ims  # noqa: E402

with open(snakemake.log[0], "w") as logf:

    def log(msg):
        print(msg, file=logf, flush=True)

    zarr_to_ims(
        snakemake.input.zarr,
        snakemake.output.ims,
        channel_names=list(snakemake.params.channel_names),
        channel_colors=snakemake.params.channel_colors,
        n_workers=snakemake.params.n_workers or snakemake.threads,
        n_threads=snakemake.threads,
        slab_z=snakemake.params.slab_z,
        staging_dir=snakemake.params.staging_dir,
        image_name=os.path.basename(snakemake.output.ims).removesuffix(".ims"),
        log=log,
    )
