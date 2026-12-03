import re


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
        device=config["basic_flatfield_corr"].get("device", "auto"),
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
            )
        ),
    resources:
        runtime=90,
        mem_mb=64000,
        gpu=1 if config["basic_flatfield_corr"].get("device", "auto") != "cpu" else 0,
    threads: 16
    benchmark:
        bids(
            root="benchmarks",
            datatype="fit_basic_flatfield",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            stain="{stain}",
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
            )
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
        mem_mb=32000,
        disk_mb=1000000,  #1TB
    threads: 32
    group:
        "preproc"
    conda:
        "../envs/basicpy.yml"
    script:
        "../scripts/apply_basic_flatfield_corr_zarr.py"


def streaming_flatcorr_constraint(column):
    """regex of samples that can be processed by blaze_tif_to_flatcorr_zarr:
    local folders/tars of Blaze tifs (not on GCS, not Imaris)"""
    values = []
    for _, row in samples.iterrows():
        if (
            "blaze" in row["acq"]
            and not is_remote_gcs(Path(row["sample_path"]))
            and not str(row["sample_path"]).rstrip("/").endswith(".ims")
        ):
            values.append(re.escape(str(row[column])))
    return "|".join(sorted(set(values))) or "nosample"


def use_streaming_flatcorr():
    return (
        config["basic_flatfield_corr"]["enabled"]
        and config["basic_flatfield_corr"].get("streaming", True)
        and config["import_blaze"].get("use_fast_reader", True)
        and not is_remote(work)
    )


rule blaze_tif_to_flatcorr_zarr:
    """ Read Blaze tifs, fit BaSiC for all channels, correct, and write the
    flatfield-corrected zarr in a single pass (no raw zarr). Alternative to
    blaze_tif_to_zarr + fit_basic_flatfield_corr + apply_basic_flatfield_corr;
    selected with basic_flatfield_corr.streaming """
    input:
        metadata_json=rules.copy_blaze_metadata.output.metadata_json,
    params:
        ome_dir=get_input_sample,
        stains=get_stains,
        intensity_rescaling=config["import_blaze"]["intensity_rescaling"],
        max_n_images=config["basic_flatfield_corr"]["max_n_images"],
        basic_opts=config["basic_flatfield_corr"]["fitting_opts"],
        device=config["basic_flatfield_corr"].get("device", "auto"),
        downsample=config["basic_flatfield_corr"].get("downsample", 4),
        out_chunks=config["basic_flatfield_corr"].get("out_chunks", [256, 256, 256]),
        n_workers=config["basic_flatfield_corr"].get("streaming_workers", 48),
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
            )
        ),
        model_dir=directory(
            bids(
                root=work,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                desc="flatcorr",
                suffix="basicmodels",
            )
        ),
    wildcard_constraints:
        subject=streaming_flatcorr_constraint("subject"),
        sample=streaming_flatcorr_constraint("sample"),
        acq=streaming_flatcorr_constraint("acq"),
    benchmark:
        bids(
            root="benchmarks",
            datatype="blaze_tif_to_flatcorr_zarr",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="benchmark.tsv",
        )
    log:
        bids(
            root="logs",
            datatype="blaze_tif_to_flatcorr_zarr",
            subject="{subject}",
            sample="{sample}",
            acq="{acq}",
            suffix="log.txt",
        ),
    threads: config["import_blaze"].get("threads", 64)
    resources:
        mem_mb=64000,
        runtime=240,
        disk_mb=1000000,
        gpu=1 if config["basic_flatfield_corr"].get("device", "auto") != "cpu" else 0,
    group:
        "preproc"
    container:
        None
    conda:
        "../envs/basicpy.yml"
    script:
        "../scripts/blaze_tif_to_flatcorr_zarr.py"


if use_streaming_flatcorr():

    ruleorder: blaze_tif_to_flatcorr_zarr > apply_basic_flatfield_corr

else:

    ruleorder: apply_basic_flatfield_corr > blaze_tif_to_flatcorr_zarr
