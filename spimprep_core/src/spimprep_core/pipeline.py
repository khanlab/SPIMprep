"""Python API: each step reads and writes a work directory, so steps can be run
separately (``spimprep import`` ... ``spimprep fuse``) or together (``run``).

WORK/
  config.yaml            settings last used
  layout.json            tiles, channels, stage positions, spacing
  raw.zarr               imported tiles (tile, c, z, y, x)
  flatfield/channel-NN/  BaSiC models
  flatcorr.zarr          flatfield-corrected tiles (3D chunks)
  affines.npz            registration affines (tile_<i>, 4x4 world zyx)
  tilegains.npz          per-tile intensity gains
  qc/                    channelscores.json, registration.json, tilegains.json,
                         fusionstats.json, provenance.json (version, host,
                         inputs, config and timings of every step)
  fused.ome.zarr         fused image, when only Imaris output was asked for
                         (deleted once the .ims is written)
  ims_staging/           .ims being written (imaris.staging_dir: work)

Outputs: OME-Zarr and/or Imaris (.ims). The formats come from ``formats`` or, if
not given, from the output path's suffix (.ome.zarr / .zarr or .ims); with both,
the output path (without suffix) gets both suffixes. Both carry the provenance
record (see ``spimprep_core.provenance``).
"""

from __future__ import annotations

import logging
import shutil
import sys
import time
from pathlib import Path

from . import config as config_mod
from . import parallel
from . import provenance
from .config import n_workers
from .io import imaris
from .io import omezarr
from .layout import TileLayout
from .steps import flatfield as flatfield_step
from .steps.fuse import fuse as fuse_step
from .steps.import_tiles import import_tiles
from .steps.register import register as register_step

log = logging.getLogger("spimprep")


def _prepare(cfg: dict, work) -> None:
    parallel.set_start_method(cfg.get("start_method", "auto"))
    config_mod.save(cfg, work)


def run_import(src_dir, work, cfg: dict):
    _prepare(cfg, work)
    # a fresh import starts a new provenance record
    provenance.save(work, {"created": provenance.now()})
    with provenance.step(work, "import", cfg):
        layout = import_tiles(src_dir, work, cfg)
    files = [f for t in layout.tiles for f in t.files]
    provenance.update(work, inputs=provenance.input_listing(layout.source_dir, files))
    return layout


def run_flatfield(work, cfg: dict, fit: bool = True, apply: bool = True):
    _prepare(cfg, work)
    if not cfg["flatfield"].get("enabled", True):
        log.info("flatfield correction disabled")
        return None
    name = (
        "flatfield" if fit and apply else "flatfield_fit" if fit else "flatfield_apply"
    )
    with provenance.step(work, name, cfg):
        if fit:
            flatfield_step.fit(work, cfg)
        if apply:
            flatfield_step.apply(work, cfg)


def run_register(work, cfg: dict):
    _prepare(cfg, work)
    with provenance.step(work, "register", cfg):
        return register_step(work, cfg)


FORMATS = ("ome_zarr", "imaris")
_SUFFIXES = {".ome.zarr": "ome_zarr", ".zarr": "ome_zarr", ".ims": "imaris"}
FUSED_WORK_ZARR = "fused.ome.zarr"


def _split_suffix(path) -> tuple[Path, str | None]:
    """'a/b.ome.zarr' -> (Path('a/b'), '.ome.zarr'); unknown suffix -> None."""
    p = Path(path)
    low = p.name.lower()
    for suffix in _SUFFIXES:
        if low.endswith(suffix):
            return p.with_name(p.name[: -len(suffix)]), p.name[-len(suffix) :]
    return p, None


def output_paths(out_path, formats=None) -> dict:
    """Output path per format, e.g. {"ome_zarr": a.ome.zarr, "imaris": a.ims}.

    Without formats, the format follows the suffix (none: OME-Zarr, adding
    .ome.zarr). With formats, a path with that format's suffix is kept as given
    and the other formats get theirs.
    """
    stem, suffix = _split_suffix(out_path)
    if not formats:
        fmt = _SUFFIXES[suffix.lower()] if suffix else "ome_zarr"
        return {
            fmt: Path(out_path) if suffix else stem.with_name(stem.name + ".ome.zarr")
        }
    unknown = set(formats) - set(FORMATS)
    if unknown:
        raise ValueError(f"unknown output format(s) {sorted(unknown)}; use {FORMATS}")
    out = {}
    for fmt in FORMATS:
        if fmt not in formats:
            continue
        if suffix and _SUFFIXES[suffix.lower()] == fmt:
            out[fmt] = Path(out_path)
        else:
            out[fmt] = stem.with_name(
                stem.name + (".ome.zarr" if fmt == "ome_zarr" else ".ims")
            )
    return out


def _auto(v):
    return None if v in (None, "auto", 0) else int(v)


def imaris_kwargs(cfg: dict, work=None) -> dict:
    """zarr_to_ims options from the config (imaris section, channel colours)."""
    icfg = cfg.get("imaris") or {}
    staging = icfg.get("staging_dir")
    if staging == "work":
        staging = Path(work) / "ims_staging" if work is not None else None
    return dict(
        n_workers=_auto(icfg.get("n_workers")) or n_workers(cfg),
        n_threads=_auto(icfg.get("n_threads")) or n_workers(cfg),
        slab_z=_auto(icfg.get("slab_z")),
        staging_dir=staging,
    )


def imaris_channel_colors(channels: list, cfg: dict):
    """Colours from ome_zarr.omero.color_mapping, only when every channel has
    one (as the Snakemake pipeline; Imaris defaults to red/green/blue/...)."""
    cmap = ((cfg.get("ome_zarr") or {}).get("omero") or {}).get("color_mapping") or {}
    if channels and all(c in cmap for c in channels):
        return [str(cmap[c]) for c in channels]
    return None


def write_imaris(zarr_path, ims_path, cfg: dict, channels=None, work=None, record=None):
    return imaris.zarr_to_ims(
        zarr_path,
        ims_path,
        channel_names=channels,
        channel_colors=imaris_channel_colors(channels or [], cfg),
        image_name=_split_suffix(ims_path)[0].name,
        provenance=record,
        **imaris_kwargs(cfg, work),
    )


def run_fuse(work, out_path, cfg: dict, formats=None) -> dict:
    """Fuse to OME-Zarr and/or Imaris. With Imaris only, the OME-Zarr goes to
    WORK/fused.ome.zarr and is deleted once the .ims is written."""
    _prepare(cfg, work)
    paths = output_paths(out_path, formats)
    zarr_out = paths.get("ome_zarr", Path(work) / FUSED_WORK_ZARR)
    outputs = {k: str(v) for k, v in paths.items()}
    started, t0 = provenance.now(), time.time()
    stats = fuse_step(work, zarr_out, cfg)
    doc = provenance.record_step(
        work, "fuse", cfg, started, time.time() - t0, outputs=outputs
    )
    record = provenance.output_record(doc)
    omezarr.write_provenance(zarr_out, record)
    if "imaris" in paths:
        started, t0 = provenance.now(), time.time()
        log.info("writing %s", paths["imaris"])
        write_imaris(
            zarr_out,
            paths["imaris"],
            cfg,
            channels=TileLayout.load(work).channels,
            work=work,
            record=record,
        )
        stats["imaris_seconds"] = round(time.time() - t0, 1)
        provenance.record_step(
            work,
            "imaris",
            None,
            started,
            time.time() - t0,
            outputs={"imaris": outputs["imaris"]},
        )
        if "ome_zarr" not in paths:
            shutil.rmtree(zarr_out, ignore_errors=True)
    return stats


def run_convert(zarr_path, ims_path, cfg: dict, channels=None, colors=None, level=0):
    """OME-Zarr -> .ims (channel names default to the zarr's omero labels).
    The .ims gets the OME-Zarr's provenance record (if any) plus this step."""
    parallel.set_start_method(cfg.get("start_method", "auto"))
    record = convert_record(zarr_path, level)
    return imaris.zarr_to_ims(
        zarr_path,
        ims_path,
        channel_names=channels,
        channel_colors=colors,
        level=level,
        image_name=_split_suffix(ims_path)[0].name,
        provenance=record,
        **imaris_kwargs(cfg),
    )


def convert_record(zarr_path, level=0) -> dict:
    try:
        doc = dict(omezarr.read_provenance(zarr_path) or {})
    except Exception:  # noqa: BLE001 - not every zarr has readable attrs
        doc = {}
    doc.setdefault("steps", [])
    doc["steps"] = list(doc["steps"]) + [
        {
            "step": "convert",
            "started": provenance.now(),
            "source": str(zarr_path),
            "level": level,
            "command": list(sys.argv),
            "software": provenance.software(),
            "host": provenance.host_info(),
        }
    ]
    return provenance.output_record(doc)


def default_work_dir(out_path) -> Path:
    stem, _ = _split_suffix(out_path)
    return stem.with_name(stem.name + "_work")


def run_all(
    src_dir,
    out_path,
    cfg: dict,
    work=None,
    clean_work: bool = False,
    formats=None,
):
    work = Path(work) if work else default_work_dir(out_path)
    t0 = time.time()
    timings = {}
    for name, fn in (
        ("import", lambda: run_import(src_dir, work, cfg)),
        ("flatfield", lambda: run_flatfield(work, cfg)),
        ("register", lambda: run_register(work, cfg)),
        ("fuse", lambda: run_fuse(work, out_path, cfg, formats)),
    ):
        ts = time.time()
        log.info("=== %s", name)
        fn()
        timings[name] = round(time.time() - ts, 1)
    log.info("done in %.0fs: %s", time.time() - t0, timings)
    if clean_work:
        for p in ("raw.zarr", flatfield_step.FLATCORR_ZARR):
            shutil.rmtree(work / p, ignore_errors=True)
    return timings
