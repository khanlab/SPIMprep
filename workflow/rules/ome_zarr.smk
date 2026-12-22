rule tif_stacks_to_ome_zarr:
    input:
        **get_storage_creds(),
        tif_dir=get_input_sample,
        metadata_json=rules.prestitched_to_metadata.output.metadata_json,
    params:
        in_tif_glob=lambda wildcards, input: os.path.join(
            input.tif_dir,
            config["import_prestitched"]["stitched_tif_glob"],
        ),
        max_downsampling_layers=config["ome_zarr"]["max_downsampling_layers"],
        rechunk_size=config["ome_zarr"]["rechunk_size"],
        scaling_method=config["ome_zarr"]["scaling_method"],
        downsampling=config["ome_zarr"]["downsampling"],
        stains=get_stains,
        uri=get_output_ome_zarr_uri(),
        storage_provider_settings=workflow.storage_provider_settings,
    output:
        **get_output_ome_zarr("prestitched"),
    threads: 32  # not benchmarked
    resources:
        runtime=720,
        mem_mb=500000,  # not benchmarked
    log:
        bids(
            root="logs",
            subject="{subject}",
            datatype="tif_stacks_to_ome_zarr",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    container:
        config["containers"]["spimprep"]
    group:
        "preproc"
    script:
        "../scripts/tif_stacks_to_ome_zarr.py"


rule ome_zarr_to_nii:
    input:
        unpack(get_ome_zarr_to_nii_input),
    params:
        zarr=get_ome_zarr_to_nii_path,
        zarrnii_kwargs={},
    output:
        nii=bids(
            root=resampled,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            level="{level}",
            stain="{stain}",
            suffix="SPIM.nii",
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="ome_zarr_to_nifti",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            level="{level}",
            stain="{stain}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="ome_zarr_to_nifti",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            level="{level}",
            stain="{stain}",
            suffix="log.txt",
        ),
    threads: 4
    resources:
        mem_mb=8000,
        runtime=120,
    group:
        "preproc"
    container:
        None
    #        config["containers"]["spimprep"]
    script:
        "../scripts/ome_zarr_to_nii.py"
