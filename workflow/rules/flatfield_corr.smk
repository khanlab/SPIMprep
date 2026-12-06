
rule fit_basic_flatfield_corr:
    """ BaSiC flatfield correction"""
    input:
        zarr=lambda wildcards: bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="rawfromgcs" if sample_is_remote(wildcards) else "raw",
            suffix="SPIM.zarr",
        ).format(**wildcards),
    params:
        channel=lambda wildcards: get_stains(wildcards).index(wildcards.stain),
        max_n_images=config["basic_flatfield_corr"]["max_n_images"],
        basic_opts=config["basic_flatfield_corr"]["fitting_opts"],
        device=get_basic_device(),
        downsample=config["basic_flatfield_corr"].get("downsample", 4),
    output:
        model_dir=temp(
            directory(
                bids(
                    root=work,
                    subject="{subject}",
                    datatype="micr",
                    sample="{sample}",
                    acq="{acq}",
                    stain="{stain}",
                    suffix="basicmodel",
                )
            ),
            group_jobs=True,
        ),
    resources:
        runtime=90,
        # measured (5000 planes, working_size 128): 9 GB PSS; GPU 0.4 busy cores, CPU 13
        mem_mb=by_basic_device(16000, 32000),
        gpu=1 if get_basic_device() != "cpu" else 0,
        tasks_per_gpu=0,
    threads: by_basic_device(8, 16)
    benchmark:
        bids(
            root="benchmarks",
            datatype="fit_basic_flatfield",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            stain="{stain}",
            device=get_basic_device(),
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="fit_basic_flatfield",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            stain="{stain}",
            suffix="log.txt",
        ),
    group:
        "preproc"
    container:
        config["containers"]["spimprep"]
    conda:
        "../envs/basicpy.yml"
    script:
        "../scripts/fit_basic_flatfield_corr_zarr.py"


rule apply_basic_flatfield_corr:
    """ apply BaSiC flatfield correction """
    input:
        zarr=lambda wildcards: bids(
            root=work,
            subject="{subject}",
            datatype="micr",
            sample="{sample}",
            acq="{acq}",
            desc="rawfromgcs" if sample_is_remote(wildcards) else "raw",
            suffix="SPIM.zarr",
        ).format(**wildcards),
        model_dirs=lambda wildcards: expand(
            rules.fit_basic_flatfield_corr.output.model_dir,
            stain=get_stains(wildcards),
            allow_missing=True,
        ),
    params:
        out_chunks=config["basic_flatfield_corr"].get("out_chunks", [256, 256, 256]),
    output:
        zarr=temp(
            directory(
                bids(
                    root=work,
                    subject="{subject}",
                    datatype="micr",
                    sample="{sample}",
                    acq="{acq}",
                    desc="flatcorr",
                    suffix="SPIM.zarr",
                )
            ),
            group_jobs=True,
        ),
    benchmark:
        bids(
            root="benchmarks",
            datatype="apply_basic_flatfield",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="apply_basic_flatfield",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    resources:
        runtime=60,
        mem_mb=96000,  # measured 65 GB PSS
        disk_mb=1000000,  #1TB
    threads: 48  # measured 41-47 busy cores
    group:
        "preproc"
    conda:
        "../envs/basicpy.yml"
    script:
        "../scripts/apply_basic_flatfield_corr_zarr.py"
