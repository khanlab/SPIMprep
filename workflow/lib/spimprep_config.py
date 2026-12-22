"""Translate the Snakemake config (config/config.yml) into spimprep_core settings.

The Blaze rules (workflow/rules/spimprep.smk) run the `spimprep` steps with a
per-sample settings file made by core_config(). The pipeline's existing keys
keep working:

  import_blaze.{intensity_rescaling, z_slab, subset_tiles_x, subset_tiles_y,
  positions_fallback}
                                          -> import.*
  stain_* columns of samples.tsv          -> import.channels
  basic_flatfield_corr.*                  -> flatfield.* (device auto: from `gpu`)
  registration_channel, overlap_scoring,
  intensity_normalization                 -> same names
  multiview_stitcher.registration         -> registration.* (multiview-stitcher
                                             options, passed through)
  multiview_stitcher.{n_parallel_pairwise_regs, min_overlap_px} -> registration.*
  multiview_stitcher.fusion.{backend, n_workers, output_chunksize, dispatch}
                                          -> fusion.* (backend auto: from `gpu`)
  ome_zarr.omero_metadata.channels        -> ome_zarr.omero (colours, window)
  ome_zarr.xyz_orientation                -> ome_zarr.xyz_orientation (default:
                                             none, as before; spimprep_core: RPI)
  imaris.{n_workers, n_threads, slab_z}   -> imaris.*
  stitching_qc.{seams, thresholds}        -> qc.*

Anything else goes in a `spimprep_core:` block, in spimprep_core's own schema
(spimprep_core/src/spimprep_core/defaults.yaml; `spimprep config` prints it); it
is applied last. Keys that no longer do anything: multiview_stitcher.fuse_dataset,
multiview_stitcher.fusion.pool, import_blaze.use_fast_reader.
"""

from __future__ import annotations

import copy

# behaviour of the former Snakemake scripts where spimprep_core's default differs
SNAKEMAKE_DEFAULTS = {
    # the registration script always left background tiles out (when it could
    # find a threshold), whatever the number of tiles
    "registration": {"exclude_background_min_tiles": 0},
    # the fused OME-Zarr had no xyz_orientation attribute (zarrnii then reads it
    # as RAS, e.g. for the niftis); spimprep_core writes RPI by default. Set
    # ome_zarr.xyz_orientation (e.g. RPI) in config.yml to write one.
    "ome_zarr": {"xyz_orientation": None},
}


def deep_merge(a: dict, b: dict) -> dict:
    out = copy.deepcopy(a)
    for k, v in (b or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def _pick(d: dict, keys) -> dict:
    return {k: copy.deepcopy(d[k]) for k in keys if d.get(k) is not None}


def flatfield_device(config: dict, gpu: bool) -> str:
    device = (config.get("basic_flatfield_corr") or {}).get("device", "auto")
    if device == "auto":
        return "cuda" if gpu else "cpu"
    return device


def fusion_backend(config: dict, gpu: bool) -> str:
    fusion = (config.get("multiview_stitcher") or {}).get("fusion") or {}
    backend = fusion.get("backend", "auto")
    if backend == "auto":
        return "cupy" if gpu else "numpy"
    return backend


def core_config(config: dict, stains: list, gpu: bool) -> dict:
    """spimprep_core settings (nested dict) for one sample."""
    c = copy.deepcopy(SNAKEMAKE_DEFAULTS)

    ib = config.get("import_blaze") or {}
    imp = _pick(ib, ("intensity_rescaling", "z_slab"))
    for k in ("subset_tiles_x", "subset_tiles_y"):
        if ib.get(k):
            imp[k] = [int(v) for v in ib[k]]
    imp["positions_fallback"] = ib.get("positions_fallback") or "none"
    imp["channels"] = [str(s) for s in stains]
    c["import"] = imp

    ff = config.get("basic_flatfield_corr") or {}
    flat = _pick(
        ff, ("enabled", "max_n_images", "downsample", "out_chunks", "fitting_opts")
    )
    flat["device"] = flatfield_device(config, gpu)
    if "write_corrected" in ff:
        flat["write_corrected"] = bool(ff["write_corrected"])
    c["flatfield"] = flat

    if config.get("registration_channel") is not None:
        c["registration_channel"] = config["registration_channel"]
    for k in ("overlap_scoring", "intensity_normalization"):
        if config.get(k):
            c[k] = copy.deepcopy(config[k])

    ms = config.get("multiview_stitcher") or {}
    reg = copy.deepcopy(ms.get("registration") or {})
    if ms.get("n_parallel_pairwise_regs") is not None:
        reg["n_parallel_pairwise_regs"] = int(ms["n_parallel_pairwise_regs"])
    if ms.get("min_overlap_px") is not None:
        reg["min_overlap_px"] = ms["min_overlap_px"]
    c["registration"] = deep_merge(c["registration"], reg)

    fus = ms.get("fusion") or {}
    fusion = {"backend": fusion_backend(config, gpu)}
    if fus.get("n_workers") not in (None, "auto"):
        fusion["n_workers"] = int(fus["n_workers"])
    if fus.get("output_chunksize"):
        fusion["output_chunksize"] = {
            k: int(v) for k, v in fus["output_chunksize"].items() if k in "zyx"
        }
    if fus.get("dispatch"):
        fusion["dispatch"] = fus["dispatch"]
    c["fusion"] = fusion

    om = ((config.get("ome_zarr") or {}).get("omero_metadata") or {}).get(
        "channels"
    ) or {}
    omero = _pick(om, ("default_color", "color_mapping"))
    window = (om.get("defaults") or {}).get("window")
    if window:
        omero["window"] = dict(window)
    if omero:
        c["ome_zarr"]["omero"] = omero
    if (config.get("ome_zarr") or {}).get("xyz_orientation"):
        c["ome_zarr"]["xyz_orientation"] = str(config["ome_zarr"]["xyz_orientation"])

    im = config.get("imaris") or {}
    # (stage_locally: the rule sets imaris.staging_dir to a folder in the work dir)
    c["imaris"] = _pick(im, ("n_workers", "n_threads", "slab_z"))

    sq = config.get("stitching_qc")
    if isinstance(sq, dict):
        qc = _pick(sq, ("seams", "thresholds"))
        if qc:
            c["qc"] = qc

    return deep_merge(c, config.get("spimprep_core") or {})
