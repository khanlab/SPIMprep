# Blaze acquisitions: import, flatfield correction, registration, fusion and
# stitching QC run as `spimprep` steps (the spimprep_core package in this repo).
# Each sample has one spimprep work folder (node-local `work`, removed once the
# sample is done); the step rules below share it and mark their completion with
# files next to it. Settings: the per-sample file from spimprep_settings
# (config.yml translated by workflow/lib/spimprep_config.py).


rule spimprep_settings:
    """spimprep_core settings for one sample (from config.yml and samples.tsv)"""
    params:
        settings=get_spimprep_settings,
    output:
        yml=temp(spimprep_file("settings.yml"), group_jobs=True),
    log:
        bids(
            root="logs",
            datatype="spimprep_settings",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    group:
        "preproc"
    localrule: True
    run:
        import yaml

        with open(output.yml, "w") as fp:
            yaml.safe_dump(params.settings, fp, sort_keys=False)


rule spimprep_import:
    """Blaze z-stacks -> spimprep work folder (tile layout, tiles; a gs:// or
    s3:// source is downloaded into it first)"""
    input:
        unpack(get_spimprep_source_input),
        settings=rules.spimprep_settings.output.yml,
    params:
        src=get_spimprep_source,
        env=spimprep_env,
    output:
        work=temp(
            directory(spimprep_work(acq="{acq,[a-zA-Z0-9]*blaze[a-zA-Z0-9]*}")),
            group_jobs=True,
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="spimprep_import",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="spimprep_import",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    threads: config["import_blaze"].get("threads", 64)  # I/O bound
    resources:
        mem_mb=32000,  # former import script: 11-16 GB PSS
        runtime=240,
        disk_mb=1000000,
    group:
        "preproc"
    container:
        None
    shell:
        "{params.env}spimprep import '{params.src}' {output.work} "
        "--config {input.settings} -j {threads} &> {log}"


rule spimprep_flatfield:
    """BaSiC flatfield fit (all channels; applied on read by the later steps,
    or written to WORK/flatcorr.zarr with basic_flatfield_corr.write_corrected)"""
    input:
        work=rules.spimprep_import.output.work,
        settings=rules.spimprep_settings.output.yml,
    output:
        done=temp(touch(spimprep_file("flatfield.done")), group_jobs=True),
    benchmark:
        bids(
            root="benchmarks",
            datatype="spimprep_flatfield",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="spimprep_flatfield",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    # as the former per-stain fits (GPU 8 cores, CPU 16): on CPU the fitted
    # profiles depend on the number of torch threads (~1e-5), and with it the
    # rounding of a few output voxels
    threads: by_basic_device(8, 16)
    resources:
        mem_mb=by_basic_device(24000, 48000),
        runtime=90,
        gpu=1 if get_basic_device() != "cpu" else 0,
        tasks_per_gpu=0,
    group:
        "preproc"
    container:
        None
    shell:
        "spimprep flatfield {input.work} --config {input.settings} -j {threads} "
        "&> {log}"


rule spimprep_register:
    """registration channel (scored on the tile overlaps), multiview-stitcher
    registration and per-tile intensity gains"""
    input:
        work=rules.spimprep_import.output.work,
        flatfield=rules.spimprep_flatfield.output.done,
        settings=rules.spimprep_settings.output.yml,
    output:
        done=temp(touch(spimprep_file("register.done")), group_jobs=True),
    benchmark:
        bids(
            root="benchmarks",
            datatype="spimprep_register",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="spimprep_register",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    threads: 48  # former registration: 32-37 busy cores
    resources:
        mem_mb=64000,  # former registration 20 GB PSS, gains and scoring less
        runtime=240,
    group:
        "preproc"
    container:
        None
    shell:
        "spimprep register {input.work} --config {input.settings} -j {threads} "
        "&> {log}"


rule spimprep_fuse:
    """fused, multiscale OME-Zarr: to the output folder (zipped with
    use_zipstore, uploaded for an s3/gcs root), or to the work folder when only
    Imaris output is asked for"""
    input:
        **get_storage_creds(),
        work=rules.spimprep_import.output.work,
        register=rules.spimprep_register.output.done,
        settings=rules.spimprep_settings.output.yml,
    params:
        out=get_spimprep_fuse_target,
        env=spimprep_env,
    output:
        **get_spimprep_fuse_output(),
    benchmark:
        bids(
            root="benchmarks",
            datatype="spimprep_fuse",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="spimprep_fuse",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    # GPU: 32 fusion workers (L40S memory), ~2 GB chunk cache each; CPU: one
    # worker per core
    threads: by_fusion_backend(56, 128)
    resources:
        mem_mb=get_fusion_mem_mb,
        runtime=480,
        gpu=1 if get_fusion_backend() == "cupy" else 0,
        tasks_per_gpu=0,
    group:
        "preproc"
    container:
        None
    shell:
        "{params.env}spimprep fuse {input.work} '{params.out}' "
        "--config {input.settings} -j {threads} &> {log}"


rule spimprep_imaris:
    """Imaris (.ims) from the fused OME-Zarr (written on local scratch first
    with imaris.stage_locally, then copied in one sequential pass)"""
    input:
        unpack(get_fused_input),
        settings=rules.spimprep_settings.output.yml,
    params:
        zarr=get_fused_zarr_path,
        channel_names=lambda wildcards: " ".join(
            f"'{s}'" for s in get_stains(wildcards)
        ),
        channel_colors=lambda wildcards: (
            "--channel-colors " + " ".join(get_imaris_channel_colors(wildcards))
            if get_imaris_channel_colors(wildcards)
            else ""
        ),
        staging=lambda wildcards: (
            "--staging-dir " + spimprep_file("ims_staging").format(**wildcards)
            if config["imaris"].get("stage_locally", True)
            else ""
        ),
    output:
        ims=bids(
            root=root,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq,[a-zA-Z0-9]*blaze[a-zA-Z0-9]*}",
            suffix="SPIM.ims",
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="spimprep_imaris",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="spimprep_imaris",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    threads: 32  # n_workers processes + threads; measured ~20 busy cores
    resources:
        # measured 136 GB PSS peak (AS296F1, 10000 x 7160 px planes); scales with
        # slab_z * Y * X (the full-resolution slab is held in shared memory)
        mem_mb=192000,
        runtime=480,
    group:
        "preproc"
    container:
        None
    shell:
        "spimprep convert {params.zarr} {output.ims} --config {input.settings} "
        "--channel-names {params.channel_names} {params.channel_colors} "
        "{params.staging} -j {threads} &> {log}"


rule spimprep_qc:
    """stitching QC: automatic checks and the HTML report (channel selection,
    flatfields, registration, tile gains, seams, timings)"""
    input:
        unpack(get_fused_input),
        settings=rules.spimprep_settings.output.yml,
    params:
        zarr=get_fused_zarr_path,
        title="sub-{subject} sample-{sample} acq-{acq}",
    output:
        html=remote_file(
            Path(root)
            / "qc"
            / "sub-{subject}_sample-{sample}_acq-{acq,[a-zA-Z0-9]*blaze[a-zA-Z0-9]*}_stitchingqc.html"
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="spimprep_qc",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="spimprep_qc",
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
    shell:
        "spimprep qc {input.work} {output.html} --fused {params.zarr} "
        "--title '{params.title}' --config {input.settings} -j {threads} &> {log}"
