# Imaris (.ims) output for the Blaze / multiview-stitcher path.
# Fusion writes an OME-Zarr to the work dir (node-local scratch, see
# mvstitcher_fusion); it is converted here to .ims on local scratch and then
# copied to the output dir in one sequential pass.


rule ome_zarr_to_imaris:
    input:
        zarr=get_fused_ome_zarr_work(),
    output:
        ims=bids(
            root=root,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq,[a-zA-Z0-9]*blaze[a-zA-Z0-9]*}",
            suffix="SPIM.ims",
        ),
    log:
        bids(
            root="logs",
            datatype="ome_zarr_to_imaris",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="ome_zarr_to_imaris",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    group:
        "preproc"
    container:
        None
    threads: 32  # n_workers processes + threads; measured ~20 busy cores
    resources:
        # measured 136 GB PSS peak (AS296F1, 10000 x 7160 px planes); scales with
        # slab_z * Y * X (the full-resolution slab is held in shared memory)
        mem_mb=192000,
        runtime=480,
    params:
        channel_names=get_stains,
        channel_colors=get_imaris_channel_colors,
        staging_dir=lambda wildcards: (
            os.path.join(work, "ims_staging")
            if work and config["imaris"].get("stage_locally", True)
            else None
        ),
        n_workers=config["imaris"]["n_workers"],
        slab_z=config["imaris"]["slab_z"],
    script:
        "../scripts/ome_zarr_to_imaris.py"


if "imaris" in get_output_formats() and "ome_zarr" in get_output_formats():

    ruleorder: export_fused_ome_zarr > zarr_to_ome_zarr

    rule export_fused_ome_zarr:
        """Copy the fused OME-Zarr from work to the output dir (zipped if
        use_zipstore), when both ome_zarr and imaris outputs are requested."""
        input:
            zarr=get_fused_ome_zarr_work(),
        output:
            **get_output_ome_zarr("blaze"),
        log:
            bids(
                root="logs",
                datatype="export_fused_ome_zarr",
                subject="{subject}",
                sample="{sample}",
                acq="{acq}",
                suffix="log.txt",
            ),
        group:
            "preproc"
        container:
            None
        threads: 8
        resources:
            mem_mb=8000,
            runtime=480,
        params:
            use_zipstore=config["use_zipstore"],
        script:
            "../scripts/export_ome_zarr.py"


rule bids_ignore:
    output:
        bids_toplevel(root, ".bidsignore"),
    log:
        "logs/bids_ignore.log",
    localrule: True
    params:
        patterns=["*.ims"],
    run:
        with open(output[0], "w") as fp:
            fp.write("\n".join(params.patterns) + "\n")
