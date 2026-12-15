from snakemake.io import strip_wildcard_constraints
import tarfile
from snakebids import bids as _bids
from upath import UPath as Path
from lib.cloud_io import is_remote, is_remote_gcs
from lib import spimprep_config


def bids(root, *args, **kwargs):
    """replacement to _bids() that adds the storage() tag
    if the path points is remote (eg s3, gcs)"""
    bids_str = _bids(root=root, *args, **kwargs)

    if is_remote(root):
        return storage(bids_str)
    else:
        return bids_str


def expand_bids(expand_kwargs, **bids_kwargs):
    """replacement to expand(_bids()) that adds the storage() tag
    if the path points is remote (eg s3, gcs), **after**
    expanding (since it is not allowed before, hence why this
    function is needed)"""

    files = expand(_bids(**bids_kwargs), **expand_kwargs)

    if is_remote(files[0]):
        return [storage(f) for f in files]
    else:
        return files


def remote_file(filename):
    if is_remote(filename):
        return storage(str(filename))
    else:
        return filename


def remote_directory(dirname):
    if is_remote(dirname):
        return storage(directory(str(dirname)))
    else:
        return directory(dirname)


def directory_bids(root, *args, **kwargs):
    """Similar to expand_bids, this replacement function
    is needed to ensure storage() comes after directory() tags"""
    bids_str = _bids(root=root, *args, **kwargs)

    if is_remote(root):
        return storage(directory(bids_str))
    else:
        return directory(bids_str)


def bids_toplevel(root, filename):
    """This obtains a path for a file at the top-level of the bids
    dataset, applying the storage() tag if it is remote"""

    bids_str = str(Path(_bids(root=root)) / filename)

    if is_remote(root):
        return storage(bids_str)
    else:
        return bids_str


def get_extension_ome_zarr():
    """This function returns a ome.zarr extension. If the file is
    remote, it appends a .snakemake_touch to the path so that the rule
     can process the file remotely without having snakemake copy it over
    (e.g. the touch file is used instead). Also appends a .zip if the
    zipstore option is enabled."""

    if config["use_zipstore"]:
        return "ome.zarr.zip"
    else:
        if is_remote(config["root"]):
            return "ome.zarr/.snakemake_touch"
        else:
            return "ome.zarr"


# GPU / CPU mode
def use_gpu():
    """config gpu: auto (GPU if cupy is installed in this environment, i.e.
    the gpu pixi env), true or false."""
    import importlib.util

    mode = config.get("gpu", "auto")
    if str(mode).lower() == "auto":
        return importlib.util.find_spec("cupy") is not None
    return bool(mode)


def get_basic_device():
    return spimprep_config.flatfield_device(config, use_gpu())


def get_fusion_backend():
    return spimprep_config.fusion_backend(config, use_gpu())


def get_fusion_n_workers(wildcards, threads):
    fusion = config.get("multiview_stitcher", {}).get("fusion", {})
    n = fusion.get("n_workers", "auto")
    if n == "auto":
        # GPU: limited by GPU memory (~0.5 GB per block worker on a 46 GB L40S);
        # CPU: one worker per core
        return 32 if get_fusion_backend() == "cupy" else threads
    return int(n)


# Per-rule cores/memory by mode, from whole-brain benchmarks (AS296F1, 80 tiles,
# 3 x 2501 x 10000 x 7160): mean busy cores / peak PSS per step, plus headroom.
def by_basic_device(gpu_value, cpu_value):
    return gpu_value if get_basic_device() != "cpu" else cpu_value


def by_fusion_backend(gpu_value, cpu_value):
    return gpu_value if get_fusion_backend() == "cupy" else cpu_value


def get_fusion_mem_mb(wildcards, threads):
    """GPU (32 workers): the per-worker chunk caches (~2 GB each) fill a 128 GB
    request on a whole brain. CPU (no cache): 162 GB PSS with 128 workers."""
    if get_fusion_backend() == "cupy":
        return 128000
    return 32000 + 1500 * get_fusion_n_workers(wildcards, threads)


# output formats
def get_output_formats():
    """Final output formats: any of 'ome_zarr', 'imaris' (config: output_formats)."""
    formats = config.get("output_formats") or ["ome_zarr"]
    if isinstance(formats, str):
        formats = [formats]
    unknown = set(formats) - {"ome_zarr", "imaris"}
    if unknown:
        raise ValueError(
            f"unknown output_formats: {unknown} (use ome_zarr and/or imaris)"
        )
    if "imaris" in formats and is_remote(config["root"]):
        raise ValueError("output_formats: imaris needs a local (non s3/gcs) root")
    return formats


def acq_has_imaris_output(acq):
    """.ims output is only produced on the Blaze (multiview-stitcher) path."""
    return "imaris" in get_output_formats() and "blaze" in acq


def get_imaris_channel_colors(wildcards):
    cmap = config["ome_zarr"]["omero_metadata"]["channels"]["color_mapping"]
    stains = get_stains(wildcards)
    # only use colors from the mapping when every stain has one (Imaris
    # defaults to red/green/blue/... otherwise)
    if all(s in cmap for s in stains):
        return [cmap[s] for s in stains]
    return None


# spimprep steps (Blaze)
def spimprep_work(acq="{acq}"):
    """the spimprep work folder of a sample (node-local `work`)"""
    return _bids(
        root=work,
        subject="{subject}",
        datatype="micr",
        sample="{sample}",
        acq=acq,
        suffix="spimprep",
    )


def spimprep_file(name):
    """a file next to the work folder (settings, step markers)"""
    return spimprep_work() + "." + name


def get_spimprep_settings(wildcards):
    return spimprep_config.core_config(config, get_stains(wildcards), use_gpu())


def get_spimprep_source(wildcards):
    """local folder (or extracted tar), or a gs:// URL (downloaded by spimprep)"""
    if sample_is_remote(wildcards):
        return get_sample_path_gs(wildcards)
    return get_input_sample(wildcards)


def get_spimprep_source_input(wildcards):
    if sample_is_remote(wildcards):
        return {"creds": os.path.expanduser(config["remote_creds"])}
    return {"sample": get_input_sample(wildcards)}


def spimprep_env(wildcards, input):
    """credentials for gs:// sources and outputs (gcsfs)"""
    if "creds" in input.keys():
        return f"GOOGLE_APPLICATION_CREDENTIALS={input.creds} "
    return ""


def fused_in_work():
    """the fused OME-Zarr stays in the work folder (WORK/fused.ome.zarr) unless
    it is written as a plain folder to a local root"""
    return (
        "ome_zarr" not in get_output_formats()
        or is_remote(config["root"])
        or config["use_zipstore"]
    )


def get_spimprep_fuse_output():
    out = {"done": temp(touch(spimprep_file("fused.done")), group_jobs=True)}
    if "ome_zarr" in get_output_formats():
        out.update(get_output_ome_zarr("blaze"))
    return out


def get_spimprep_fuse_target(wildcards, output):
    """where `spimprep fuse` writes: the work folder (Imaris only), the s3/gcs
    URI (uploaded from the work folder), or the output (folder or .zip)"""
    if "ome_zarr" not in get_output_formats():
        return os.path.join(spimprep_work().format(**wildcards), "fused.ome.zarr")
    if is_remote(config["root"]) and not config["use_zipstore"]:
        return get_output_ome_zarr_uri().format(**wildcards)
    return output.zarr


def get_fused_zarr_path(wildcards):
    if fused_in_work():
        return os.path.join(spimprep_work().format(**wildcards), "fused.ome.zarr")
    return _bids(
        root=root,
        subject="{subject}",
        datatype="micr",
        sample="{sample}",
        acq="{acq}",
        suffix="SPIM.ome.zarr",
    ).format(**wildcards)


def get_fused_input(wildcards):
    """the work folder and the end of fusion (the fused image itself is read
    from get_fused_zarr_path)"""
    return {
        "work": spimprep_work().format(**wildcards),
        "fused": spimprep_file("fused.done").format(**wildcards),
    }


def stitching_qc_opts():
    opts = config.get("stitching_qc", True)
    return opts if isinstance(opts, dict) else {"enabled": bool(opts)}


def get_stitching_qc_targets(i):
    """stitching QC report for a sample (stitched by SPIMprep: blaze only)"""
    if "blaze" not in samples.loc[i, "acq"] or not stitching_qc_opts().get(
        "enabled", True
    ):
        return []
    return [
        remote_file(
            Path(root)
            / "qc"
            / "sub-{subject}_sample-{sample}_acq-{acq}_stitchingqc.html".format(
                subject=samples.loc[i, "subject"],
                sample=samples.loc[i, "sample"],
                acq=samples.loc[i, "acq"],
            )
        )
    ]


# targets
def get_all_targets():
    targets = []
    for i in range(len(samples)):
        targets.extend(
            expand_bids(
                root=root,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                suffix="SPIM.{extension}",
                expand_kwargs=dict(
                    subject=samples.loc[i, "subject"],
                    sample=samples.loc[i, "sample"],
                    acq=samples.loc[i, "acq"],
                    extension=get_target_extensions(samples.loc[i, "acq"]),
                ),
            )
        )
        targets.extend(
            expand_bids(
                root=resampled,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                level="{level}",
                stain="{stain}",
                suffix="SPIM.nii",
                expand_kwargs=dict(
                    subject=samples.loc[i, "subject"],
                    sample=samples.loc[i, "sample"],
                    acq=samples.loc[i, "acq"],
                    level=config["nifti"]["levels"],
                    stain=get_stains_by_row(i),
                ),
            )
        )
        targets.extend(get_stitching_qc_targets(i))
    return targets


def get_target_extensions(acq):
    exts = ["json"]
    if "ome_zarr" in get_output_formats() or not acq_has_imaris_output(acq):
        exts.append(get_extension_ome_zarr())
    if acq_has_imaris_output(acq):
        exts.append("ims")
    return exts


def get_bids_toplevel_targets():
    targets = []
    targets.append(bids_toplevel(root, "README.md"))
    targets.append(bids_toplevel(root, "dataset_description.json"))
    targets.append(bids_toplevel(root, "samples.tsv"))
    targets.append(bids_toplevel(root, "samples.json"))
    targets.append(bids_toplevel(resampled, "dataset_description.json"))
    if "imaris" in get_output_formats():
        targets.append(bids_toplevel(root, ".bidsignore"))
    return targets


def sample_is_remote(wildcards):
    return is_remote_gcs(Path(get_sample_path(wildcards)))


def get_input_sample(wildcards):
    """returns path to extracted sample or path to provided input folder"""
    sample_path = Path(get_sample_path(wildcards))
    if is_remote_gcs(sample_path):
        return rules.cp_from_gcs.output.ome_dir.format(**wildcards)

    if sample_path.is_dir():
        return get_sample_path_remote(wildcards)

    elif tarfile.is_tarfile(sample_path):
        # sample was a tar file, so point to the extracted folder
        return rules.extract_sample.output.ome_dir.format(**wildcards)

    elif sample_path.suffixes[-1] == ".ims":
        return get_sample_path_remote(wildcards)
    else:
        print(f"unsupported input: {sample_path}")


def get_metadata_json(wildcards):
    """returns path to metadata, extracted from local or gcs"""
    sample_path = Path(get_sample_path(wildcards))

    if is_remote_gcs(sample_path):
        return rules.blaze_to_metadata_gcs.output.metadata_json.format(**wildcards)
    else:
        return rules.blaze_to_metadata.output.metadata_json.format(**wildcards)


# import
def cmd_extract_sample(wildcards, input, output):
    cmds = []

    # supports tar, tar.gz, tgz, or folder name
    sample_path = Path(input.sample_path)
    suffix = sample_path.suffix
    if sample_path.is_dir():
        # we have a directory
        print("input directory not copied/extracted by this rule")

    elif tarfile.is_tarfile(sample_path):
        # we have a tar file
        # check if gzipped:
        cmds.append(f"mkdir -p {output}")
        if suffix == "gz" or suffix == "tgz":
            cmds.append(f"tar -xzf {input} -C {output}")
        else:
            cmds.append(f"tar -xf {input} -C {output}")

    else:
        print(f"unsupported input: {sample_path}")

    return " && ".join(cmds)


def get_sample_path_remote(wildcards):
    path = get_sample_path(wildcards)
    if is_remote(path):
        return storage(path)
    else:
        return path


def get_sample_path_gs(wildcards):
    path = Path(get_sample_path(wildcards)).path
    return f"gs://{path}"


def get_sample_path(wildcards):
    df = samples.query(
        f"subject=='{wildcards.subject}' and sample=='{wildcards.sample}' and acq=='{wildcards.acq}'"
    )
    return df.sample_path.to_list()[0]


def get_stains_by_row(i):
    # Select columns that match the pattern 'stain_'
    stain_columns = samples.filter(like="stain_").columns

    # Select values for a given row
    return samples.loc[i, stain_columns].dropna().tolist()


def get_stains(wildcards):
    df = samples.query(
        f"subject=='{wildcards.subject}' and sample=='{wildcards.sample}' and acq=='{wildcards.acq}'"
    )

    # Select columns that match the pattern 'stain_'
    stain_columns = df.filter(like="stain_").columns

    return df.iloc[0][stain_columns].dropna().tolist()


def get_output_ome_zarr_uri():
    uri = _bids(
        root=root,
        subject="{subject}",
        datatype="micr",
        sample="{sample}",
        acq="{acq}",
        suffix="SPIM.{ext}".format(
            ext="ome.zarr.zip" if config["use_zipstore"] else "ome.zarr"
        ),
    )
    if is_remote(config["root"]):
        return uri
    else:
        return "local://" + uri


def get_output_ome_zarr(acq_type):
    if is_remote(config["root"]):

        if config["use_zipstore"]:
            return {
                "zarr": bids(
                    root=root,
                    subject="{subject}",
                    datatype="micr",
                    sample="{sample}",
                    acq=f"{{acq,[a-zA-Z0-9]*{acq_type}[a-zA-Z0-9]*}}",
                    suffix="SPIM.ome.zarr.zip",
                )
            }
        else:
            return {
                "zarr": touch(
                    bids(
                        root=root,
                        subject="{subject}",
                        datatype="micr",
                        sample="{sample}",
                        acq=f"{{acq,[a-zA-Z0-9]*{acq_type}[a-zA-Z0-9]*}}",
                        suffix="SPIM.ome.zarr/.snakemake_touch",
                    )
                )
            }
    else:
        if config["use_zipstore"]:
            return {
                "zarr": bids(
                    root=root,
                    subject="{subject}",
                    datatype="micr",
                    sample="{sample}",
                    acq=f"{{acq,[a-zA-Z0-9]*{acq_type}[a-zA-Z0-9]*}}",
                    suffix="SPIM.ome.zarr.zip",
                )
            }
        else:
            return {
                "zarr": directory_bids(
                    root=root,
                    subject="{subject}",
                    datatype="micr",
                    sample="{sample}",
                    acq=f"{{acq,[a-zA-Z0-9]*{acq_type}[a-zA-Z0-9]*}}",
                    suffix="SPIM.ome.zarr",
                )
            }


def get_ome_zarr_to_nii_input(wildcards):
    if "blaze" in wildcards.acq:
        return get_fused_input(wildcards)
    return {"zarr": get_input_ome_zarr_to_nii(wildcards)}


def get_ome_zarr_to_nii_path(wildcards, input):
    if "blaze" in wildcards.acq:
        return get_fused_zarr_path(wildcards)
    return input.zarr


def get_input_ome_zarr_to_nii(wildcards):
    """input function for ome_zarr_to_nii (other than Blaze)"""
    if is_remote(root):
        if config["use_zipstore"]:
            return bids(
                root=work,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                suffix="SPIM.ome.zarr.zip",
            ).format(**wildcards)
        else:
            return bids(
                root=root,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                suffix="SPIM.ome.zarr/.snakemake_touch",
            ).format(**wildcards)
    else:
        if config["use_zipstore"]:
            return bids(
                root=root,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                suffix="SPIM.ome.zarr.zip",
            ).format(**wildcards)
        else:
            return bids(
                root=root,
                subject="{subject}",
                datatype="micr",
                sample="{sample}",
                acq="{acq}",
                suffix="SPIM.ome.zarr",
            ).format(**wildcards)


def get_storage_creds():
    """for rules that deal with remote storage directly"""
    protocol = Path(config["root"]).protocol
    if protocol == "gcs":
        # currently only works with gcs
        creds = os.path.expanduser(config["remote_creds"])
        return {"creds": creds}
    else:
        return {}
