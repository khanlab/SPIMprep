
rule score_overlap_channels:
    """score each channel on the tile overlaps (tissue coverage, cross-correlation)
    and select the channel used for registration (config registration_channel:
    auto, a stain name or a channel index)"""
    input:
        zarr=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}",
            suffix="SPIM.zarr",
        ),
        metadata_json=rules.copy_blaze_metadata.output.metadata_json,
    params:
        channels=get_stains,
        selection=config.get("registration_channel", "auto"),
        opts=config.get("overlap_scoring", {}),
    output:
        json=bids(
            root="qc",
            datatype="overlap_channels",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}",
            suffix="channelscores.json",
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="score_overlap_channels",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="score_overlap_channels",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}",
            suffix="log.txt",
        ),
    threads: 32
    resources:
        mem_mb=16000,
        runtime=60,
    group:
        "preproc"
    container:
        None
    script:
        "../scripts/score_overlap_channels.py"


rule mvstitcher_registration:
    input:
        **get_storage_creds(),
        zarr=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}",
            suffix="SPIM.zarr",
        ),
        metadata_json=rules.copy_blaze_metadata.output.metadata_json,
        channel_json=rules.score_overlap_channels.output.json,
    params:
        channels=get_stains,
        registration_opts=config["multiview_stitcher"]["registration"],
        fusion_opts=config["multiview_stitcher"]["fusion"],
        n_parallel_pairwise_regs=config["multiview_stitcher"].get(
            "n_parallel_pairwise_regs", 64
        ),
        min_overlap_px=config["multiview_stitcher"].get("min_overlap_px", 24),
        uri=get_output_ome_zarr_uri(),
        storage_provider_settings=workflow.storage_provider_settings,
    output:
        affines=temp(
            bids(
                root=work,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                desc="mvstitched{desc}",
                suffix="affines.npz",
            ),
            group_jobs=True,
        ),
        reg_result_pkl=temp(
            bids(
                root=work,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                desc="mvstitched{desc}",
                suffix="regresult.pkl",
            ),
            group_jobs=True,
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="mvstitcher_registration",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="mvstitcher_registration",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}",
            suffix="log.txt",
        ),
    threads: 48  # measured 32-37 busy cores
    resources:
        mem_mb=48000,  # measured 20 GB PSS
        runtime=240,
    group:
        "preproc"
    container:
        None
    conda:
        "../envs/multiview_stitcher.yml"
    script:
        "../scripts/mvstitcher_registration.py"


rule mvstitcher_reg_plots:
    input:
        reg_result_pkl=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="mvstitched{desc}",
            suffix="regresult.pkl",
        ),
    output:
        pairwise_plot=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="mvstitched{desc}",
            suffix="pairwiseqc.png",
        ),
        groupwise_plot=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="mvstitched{desc}",
            suffix="groupwiseqc.png",
        ),
    threads: 1
    resources:
        mem_mb=4000,
        runtime=30,
    group:
        "preproc"
    container:
        None
    conda:
        "../envs/multiview_stitcher.yml"
    script:
        "../scripts/mvstitcher_reg_plots.py"


ruleorder: mvstitcher_fusion > zarr_to_ome_zarr


rule estimate_tile_gains:
    """per-tile intensity gains from registered tile overlaps (least squares over
    all overlapping pairs); applied to the tiles during fusion"""
    input:
        zarr=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}".format(desc=get_fusion_input_desc()),
            suffix="SPIM.zarr",
        ),
        metadata_json=rules.copy_blaze_metadata.output.metadata_json,
        affines=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="mvstitched{desc}".format(desc=get_fusion_input_desc()),
            suffix="affines.npz",
        ),
        channel_json=bids(
            root="qc",
            datatype="overlap_channels",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}".format(desc=get_fusion_input_desc()),
            suffix="channelscores.json",
        ),
    params:
        opts=config.get("intensity_normalization", {}),
        channels=get_stains,
    output:
        gains=temp(
            bids(
                root=work,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                desc="mvstitched{desc}".format(desc=get_fusion_input_desc()),
                suffix="tilegains.npz",
            ),
            group_jobs=True,
        ),
        qc=bids(
            root="qc",
            datatype="tile_gains",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="tilegains.json",
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="estimate_tile_gains",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="estimate_tile_gains",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    threads: 32
    resources:
        mem_mb=32000,
        runtime=60,
    group:
        "preproc"
    container:
        None
    script:
        "../scripts/estimate_tile_gains.py"


rule mvstitcher_fusion:
    input:
        unpack(get_tile_gains_input),
        **get_storage_creds(),
        zarr=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="{desc}".format(
                desc="flatcorr" if config["basic_flatfield_corr"]["enabled"] else "raw"
            ),
            suffix="SPIM.zarr",
        ),
        metadata_json=rules.copy_blaze_metadata.output.metadata_json,
        affines=bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="mvstitched{desc}".format(
                desc="flatcorr" if config["basic_flatfield_corr"]["enabled"] else "raw"
            ),
            suffix="affines.npz",
        ),
    params:
        channels=get_stains,
        registration_opts=config["multiview_stitcher"]["registration"],
        fusion_opts=config["multiview_stitcher"]["fusion"],
        backend=get_fusion_backend(),
        n_workers=get_fusion_n_workers,
        # throughput / GPU utilisation summary, next to the benchmark file
        stats_json=bids(
            root="benchmarks",
            datatype="mvstitcher_fusion",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            backend=get_fusion_backend(),
            suffix="fusionstats.json",
        ),
        uri=get_output_ome_zarr_uri(),
        storage_provider_settings=workflow.storage_provider_settings,
    output:
        # with imaris output, fuse to node-local work; the .ims (and the final
        # OME-Zarr, if requested) are written from there
        **(
            {
                "zarr": temp(
                    directory(get_fused_ome_zarr_work()),
                    group_jobs=True,
                )
            }
            if fusion_to_work()
            else get_output_ome_zarr("blaze")
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="mvstitcher_fusion",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            backend=get_fusion_backend(),
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="mvstitcher_fusion",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    # GPU: 32 workers (L40S memory limit), ~30 busy cores; CPU: one worker per core
    threads: by_fusion_backend(32, 128)
    resources:
        mem_mb=get_fusion_mem_mb,
        runtime=480,
        gpu=1 if get_fusion_backend() == "cupy" else 0,
        tasks_per_gpu=0,
    group:
        "preproc"
    container:
        None
    conda:
        "../envs/multiview_stitcher.yml"
    script:
        "../scripts/mvstitcher_fusion.py"


rule stitching_qc_report:
    """per-sample stitching QC report (html): channel selection, BaSiC flatfields,
    registration corrections, per-tile gains and overlap mismatch, step timings,
    fused overview"""
    input:
        unpack(get_stitching_qc_inputs),
    params:
        title="sub-{subject} sample-{sample} acq-{acq}",
        stains=get_stains,
        benchmark_glob="benchmarks/sub-{subject}/*/sub-{subject}_sample-{sample}_acq-{acq}_*benchmark.tsv",
        seam_opts=stitching_qc_opts().get("seams", {}),
        settings={
            k: config.get(k)
            for k in (
                "registration_channel",
                "overlap_scoring",
                "basic_flatfield_corr",
                "intensity_normalization",
                "multiview_stitcher",
            )
        },
    output:
        html=remote_file(
            Path(root)
            / "qc"
            / "sub-{subject}_sample-{sample}_acq-{acq}_stitchingqc.html"
        ),
    log:
        bids(
            root="logs",
            datatype="stitching_qc_report",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    threads: 8
    resources:
        mem_mb=32000,
        runtime=60,
    group:
        "preproc"
    container:
        None
    script:
        "../scripts/stitching_qc_report.py"
