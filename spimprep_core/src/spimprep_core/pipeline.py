"""Python API: each step reads and writes a work directory, so steps can be run
separately (``spimprep import`` ... ``spimprep fuse``) or together (``run``).

WORK/
  config.yaml            settings last used
  layout.json            tiles, channels, stage positions, spacing
  raw.zarr               imported tiles (tile, c, z, y, x)
  flatfield/channel-NN/  BaSiC models (applied on read by the later steps)
  flatcorr.zarr          flatfield-corrected tiles, only with
                         flatfield.write_corrected
  affines.npz            registration affines (tile_<i>, 4x4 world zyx)
  tilegains.npz          per-tile intensity gains
  even_blur/             corrected raw tiles, only with even_blur.enabled
  measurementInfo.txt    copy of the source's acquisition settings, if any
  qc/                    import.json, channelscores.json, registration.json,
                         tilegains.json, fusionstats.json, timings.json,
                         imagequality.json (raw tiles, reported only),
                         summary.json (automatic checks, see spimprep_core.qc),
                         provenance.json (version, host, inputs, config and
                         timings of every step, see spimprep_core.provenance)
  source/                Blaze files downloaded from a remote source (gs://,
                         s3://, ...; see spimprep_core.io.remote)
  fused.ome.zarr         fused image, when only Imaris output was asked for
                         (deleted once the .ims is written), or before it is
                         zipped or uploaded (output .ome.zarr.zip or a URL)
  ims_staging/           .ims being written (imaris.staging_dir: work)

Outputs: OME-Zarr and/or Imaris (.ims). The formats come from ``formats`` or, if
not given, from the output path's suffix (.ome.zarr / .zarr or .ims); with both,
the output path (without suffix) gets both suffixes. Both carry the provenance
record (see ``spimprep_core.provenance``). An OME-Zarr output can also be a
``.ome.zarr.zip`` or a remote URL (``gs://.../a.ome.zarr``; written locally,
then zipped or uploaded); the input of ``import`` and ``run`` can be a remote
folder (downloaded to WORK/source first). ``run`` also keeps WORK's small files
next to the output, in <output>_spimprep/ (see ``spimprep_core.runfiles``); with
a remote output they stay in WORK.
"""

from __future__ import annotations

import contextlib
import json
import logging
import shutil
import sys
import time
from pathlib import Path

from . import config as config_mod
from . import events
from . import parallel
from . import provenance, readstats
from .config import n_workers
from .io import imaris
from .io import omezarr
from .io import remote
from .io.measurement_info import MEASUREMENT_INFO, warn_fallback
from .layout import TileLayout
from .steps import even_blur as even_blur_step
from .steps import flatfield as flatfield_step
from .steps.fuse import fuse as fuse_step
from .steps.import_tiles import import_tiles
from .steps.register import register as register_step

log = logging.getLogger("spimprep")


TIMINGS_JSON = "qc/timings.json"


def _peak_rss_mb() -> dict:
    """Peak resident memory (MB) of this process and of its finished children
    (worker pools); empty where the resource module is missing (Windows)."""
    try:
        import resource
    except ImportError:
        return {}
    unit = 1 / 1024**2 if sys.platform == "darwin" else 1 / 1024  # bytes / KB
    return {
        "self": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * unit),
        "children": round(
            resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss * unit
        ),
    }


@contextlib.contextmanager
def timed_step(work, name: str):
    """Record the wall time (and peak memory so far) of a step in
    WORK/qc/timings.json (the QC report's step timings); a rerun of a step
    replaces its entry."""
    t0 = time.time()
    start = time.strftime("%Y-%m-%dT%H:%M:%S")
    with readstats.step(name):
        yield
    record_timing(work, name, time.time() - t0, start)


def record_timing(work, name: str, seconds: float, started: str, **extra) -> None:
    """One entry of WORK/qc/timings.json (see timed_step)."""
    path = Path(work) / TIMINGS_JSON
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        steps = json.loads(path.read_text()) if path.exists() else {}
    except ValueError:
        steps = {}
    steps[name] = dict(
        seconds=round(seconds, 1),
        started=started,
        peak_rss_mb=_peak_rss_mb(),
        **extra,
    )
    path.write_text(json.dumps(steps, indent=1))


def _prepare(cfg: dict, work) -> None:
    parallel.set_start_method(cfg.get("start_method", "auto"))
    config_mod.save(cfg, work)


def _copy_measurement_info(src_dir, work) -> None:
    src = Path(src_dir) / MEASUREMENT_INFO
    if src.is_file():
        shutil.copyfile(src, Path(work) / MEASUREMENT_INFO)


def local_source(src_dir, work, cfg: dict):
    """A remote source (gs://, s3://, ...) is downloaded to WORK/source first."""
    if remote.is_remote(src_dir):
        Path(work).mkdir(parents=True, exist_ok=True)
        with events.step("download"), timed_step(work, "download"):
            return remote.stage_source(str(src_dir), work, cfg)
    return remote.local_path(src_dir)


def run_import(src_dir, work, cfg: dict, info_dir=None):
    """info_dir: folder with measurementInfo.txt, if not src_dir."""
    _prepare(cfg, work)
    src_dir = local_source(src_dir, work, cfg)
    _copy_measurement_info(src_dir, work)
    # a fresh import starts a new provenance record
    provenance.save(work, {"created": provenance.now()})
    with events.step("import"), provenance.step(work, "import", cfg), timed_step(
        work, "import"
    ):
        layout = import_tiles(src_dir, work, cfg, info_dir)
    files = [f for t in layout.tiles for f in t.files]
    provenance.update(
        work,
        inputs=provenance.input_listing(layout.source_dir, files),
        tile_positions=layout.extra.get("positions"),
    )
    return layout


def run_import_overlapped(src_dir, work, cfg: dict):
    """Import with the flatfield fit and most of registration alongside
    (import.overlap, see steps.overlap); returns (layout, Overlap), the Overlap
    to pass to run_register. Records the import and the flatfield fit (which
    ran during the import) as steps."""
    from .steps import overlap

    _prepare(cfg, work)
    src_dir = local_source(src_dir, work, cfg)
    _copy_measurement_info(src_dir, work)
    provenance.save(work, {"created": provenance.now()})
    with events.step("import"), provenance.step(work, "import", cfg), timed_step(
        work, "import"
    ):
        layout, pre = overlap.import_overlapped(src_dir, work, cfg)
    files = [f for t in layout.tiles for f in t.files]
    provenance.update(
        work,
        inputs=provenance.input_listing(layout.source_dir, files),
        tile_positions=layout.extra.get("positions"),
    )
    fit_s = pre.stats.get("flatfield_fit_s")
    if fit_s is not None:
        started = provenance.now()
        provenance.record_step(work, "flatfield_fit", cfg, started, fit_s)
        record_timing(
            work,
            "flatfield fit",
            fit_s,
            time.strftime("%Y-%m-%dT%H:%M:%S"),
            during_import=True,
        )
    return layout, pre


def release_memory() -> None:
    """Collect garbage and give freed heap back to the OS (glibc only), so
    worker pools forked afterwards start from a smaller parent."""
    import ctypes
    import gc

    gc.collect()
    if sys.platform.startswith("linux"):
        try:
            ctypes.CDLL("libc.so.6").malloc_trim(0)
        except (OSError, AttributeError):
            pass
    try:
        rss = Path("/proc/self/status").read_text().split("VmRSS:")[1].split()[0]
        log.info("memory released: %d MB resident", int(rss) // 1024)
    except (OSError, IndexError, ValueError):
        pass


def run_flatfield(work, cfg: dict, fit: bool = True, apply: bool = True):
    with events.step("flatfield"):
        return _run_flatfield(work, cfg, fit, apply)


def _run_flatfield(work, cfg: dict, fit: bool, apply: bool):
    _prepare(cfg, work)
    if not cfg["flatfield"].get("enabled", True):
        log.info("flatfield correction disabled")
        return None
    name = (
        "flatfield" if fit and apply else "flatfield_fit" if fit else "flatfield_apply"
    )
    with provenance.step(work, name, cfg):
        if fit:
            with timed_step(work, "flatfield fit"):
                flatfield_step.fit(work, cfg)
        if apply and flatfield_step.write_corrected(cfg):
            with timed_step(work, "flatfield apply"):
                flatfield_step.apply(work, cfg)
        elif apply:
            flatfield_step.apply(work, cfg)  # logs that it is applied on read


def run_register(work, cfg: dict, pre=None):
    """pre: results computed during the import (run_import_overlapped)."""
    _prepare(cfg, work)
    with events.step("register"), provenance.step(work, "register", cfg), timed_step(
        work, "register"
    ):
        return register_step(work, cfg, pre=pre)


def run_even_blur(work, cfg: dict):
    """Experimental (even_blur.enabled): corrected raw tiles for the fusion."""
    _prepare(cfg, work)
    with events.step("even_blur"), provenance.step(work, "even_blur", cfg), timed_step(
        work, "even_blur"
    ):
        return even_blur_step.even_blur(work, cfg)


FORMATS = ("ome_zarr", "imaris")
_SUFFIXES = {
    ".ome.zarr.zip": "ome_zarr",
    ".ome.zarr": "ome_zarr",
    ".zarr": "ome_zarr",
    ".ims": "imaris",
}
FUSED_WORK_ZARR = "fused.ome.zarr"


def _split_suffix(path) -> tuple[Path, str | None]:
    """'a/b.ome.zarr' -> (Path('a/b'), '.ome.zarr'); unknown suffix -> None."""
    p = Path(path)
    low = p.name.lower()
    for suffix in _SUFFIXES:
        if low.endswith(suffix):
            return p.with_name(p.name[: -len(suffix)]), p.name[-len(suffix) :]
    return p, None


def exported_output(out_path) -> bool:
    """An OME-Zarr output that is fused locally first, then zipped or uploaded."""
    return remote.is_remote(out_path) or remote.is_zip(out_path)


def output_paths(out_path, formats=None) -> dict:
    """Output path per format, e.g. {"ome_zarr": a.ome.zarr, "imaris": a.ims}.

    Without formats, the format follows the suffix (none: OME-Zarr, adding
    .ome.zarr). With formats, a path with that format's suffix is kept as given
    and the other formats get theirs.
    """
    if exported_output(out_path):
        if formats and set(formats) != {"ome_zarr"}:
            raise ValueError(
                f"{out_path}: a zipped or remote output can only be an OME-Zarr"
            )
        return {"ome_zarr": str(out_path)}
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
    export_to = paths["ome_zarr"] if exported_output(out_path) else None
    if export_to or "ome_zarr" not in paths:
        zarr_out = Path(work) / FUSED_WORK_ZARR
    else:
        zarr_out = paths["ome_zarr"]
    outputs = {k: str(v) for k, v in paths.items()}
    started, t0 = provenance.now(), time.time()
    with events.step("fuse"), timed_step(work, "fuse"):
        stats = fuse_step(work, zarr_out, cfg)
    doc = provenance.record_step(
        work, "fuse", cfg, started, time.time() - t0, outputs=outputs
    )
    record = provenance.output_record(doc)
    omezarr.write_provenance(zarr_out, record)
    if "imaris" in paths:
        started, t0 = provenance.now(), time.time()
        log.info("writing %s", paths["imaris"])
        with events.step("imaris"), timed_step(work, "imaris"):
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
    if export_to:
        started, t0 = provenance.now(), time.time()
        with events.step("export"), timed_step(work, "export"):
            remote.export_ome_zarr(zarr_out, export_to)
        stats["export_seconds"] = round(time.time() - t0, 1)
        provenance.record_step(
            work, "export", None, started, time.time() - t0, outputs=outputs
        )
    # where the outputs went (the QC report reads the fused image from there;
    # for a zipped or uploaded output, the local copy in WORK)
    stats["outputs"] = {
        k: str(Path(v).resolve()) for k, v in paths.items() if not exported_output(v)
    }
    if export_to:
        stats["outputs"]["exported"] = str(export_to)
        stats["outputs"]["ome_zarr"] = str(Path(zarr_out).resolve())
    fs = Path(work) / "qc" / "fusionstats.json"
    fs.write_text(json.dumps(stats, indent=1))
    return stats


def default_report_path(out_path) -> Path:
    stem, _ = _split_suffix(out_path)
    return stem.with_name(stem.name + "_qc.html")


def run_qc(work, report=None, cfg: dict | None = None, fused=None, title=None) -> dict:
    """Automatic checks (WORK/qc/summary.json) and the HTML report (default
    WORK/qc/report.html; report=False: checks only). Returns the summary."""
    from . import qc

    cfg = cfg if cfg is not None else config_mod.load(work=work)
    with events.step("qc"), timed_step(work, "qc"):
        summary = qc.run(work, report=report, cfg=cfg, fused=fused, title=title)
        events.emit(
            "qc",
            status=summary.get("status"),
            n_flags=summary.get("n_flags"),
            flags=summary.get("flags", []),
            report=summary.get("report"),
        )
    return summary


def run_convert(zarr_path, ims_path, cfg: dict, channels=None, colors=None, level=0):
    """OME-Zarr -> .ims (channel names default to the zarr's omero labels).
    The .ims gets the OME-Zarr's provenance record (if any) plus this step."""
    parallel.set_start_method(cfg.get("start_method", "auto"))
    record = convert_record(zarr_path, level)
    with events.step("convert"):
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


def run_files_dir(out_path) -> Path:
    """Where `run` keeps the small files of the run (see runfiles)."""
    stem, _ = _split_suffix(remote.local_path(out_path))
    return stem.with_name(stem.name + "_spimprep")


def default_work_dir(out_path) -> Path:
    if remote.is_remote(out_path):
        raise ValueError(f"{out_path}: a remote output needs a work folder (--work)")
    stem, _ = _split_suffix(remote.local_path(out_path))
    return stem.with_name(stem.name + "_work")


def run_all(
    src_dir,
    out_path,
    cfg: dict,
    work=None,
    clean_work: bool = False,
    formats=None,
    reuse=None,
):
    """The whole pipeline. reuse: the <output>_spimprep folder of an earlier run
    of the same tiles, to fuse again without fitting (see runfiles.Reuse)."""
    from .runfiles import Reuse, RunFiles

    if even_blur_step.enabled(cfg):
        even_blur_step.check(cfg)  # before anything is read or written
    work = Path(work) if work else default_work_dir(out_path)
    remote_source = remote.is_remote(src_dir)
    if remote_source:
        (work / TIMINGS_JSON).unlink(missing_ok=True)  # a fresh run
    src_dir = local_source(src_dir, work, cfg)
    # checks the folder and the tiles, before anything is written
    saved = Reuse(reuse, src_dir, cfg) if reuse else None
    if remote.is_remote(out_path):
        files = RunFiles(work, None, cfg)  # they stay in WORK
    else:
        files = RunFiles(work, run_files_dir(out_path), cfg)
    if saved is not None:
        saved.load_into(work)
    t0 = time.time()
    timings = {}
    if not remote_source:
        (work / TIMINGS_JSON).unlink(missing_ok=True)  # a fresh run
    from .steps import overlap

    from .steps.import_tiles import import_mode

    direct = import_mode(cfg, src_dir) == "direct"
    # reuse: there is nothing to fit during the import
    overlapped = saved is None and overlap.enabled(cfg, src_dir)
    if overlapped and direct:
        # nothing to overlap: there is no copy to wait for
        log.info("import.overlap is off: import.mode is direct (no raw.zarr copy)")
        overlapped = False
    if overlapped:
        ok, why = overlap.supported(cfg)
        if not ok:
            log.warning("import.overlap is off: %s", why)
            overlapped = False
    state = {}
    if saved is not None:

        def import_saved():
            run_import(src_dir, work, cfg, info_dir=saved.info_dir)
            saved.after_import(work)

        steps = [
            ("import", import_saved),
            ("flatfield", lambda: run_flatfield(work, cfg, fit=False)),
        ]
    elif overlapped:
        steps = [
            (
                "import",
                lambda: state.update(pre=run_import_overlapped(src_dir, work, cfg)[1]),
            ),
            # the models are fitted during the import (apply: on read)
            ("flatfield", lambda: run_flatfield(work, cfg, fit=False)),
            ("register", lambda: run_register(work, cfg, pre=state.pop("pre"))),
            # before fusion forks its workers: the pairwise registrations ran
            # in this process (dask threads), leaving freed heap behind
            ("release memory", release_memory),
        ]
    else:
        steps = [
            ("import", lambda: run_import(src_dir, work, cfg)),
            ("flatfield", lambda: run_flatfield(work, cfg)),
            ("register", lambda: run_register(work, cfg)),
        ]
    if even_blur_step.enabled(cfg):
        steps.append(("even_blur", lambda: run_even_blur(work, cfg)))
    steps.append(("fuse", lambda: run_fuse(work, out_path, cfg, formats)))
    qcfg = cfg.get("qc") or {}
    if qcfg.get("enabled", True):
        if not qcfg.get("report", True):
            report = False
        elif remote.is_remote(out_path):
            report = None  # WORK/qc/report.html
        else:
            report = default_report_path(remote.local_path(out_path))
        title = _split_suffix(str(out_path).rstrip("/"))[0].name
        steps.append(("qc", lambda: run_qc(work, report, cfg, title=title)))
    try:
        for name, fn in steps:
            ts = time.time()
            log.info("=== %s", name)
            fn()
            timings[name] = round(time.time() - ts, 1)
            files.save()
    except BaseException:  # also Ctrl+C
        files.failed()
        raise
    files.finish()
    log.info("done in %.0fs: %s", time.time() - t0, timings)
    warn_fallback(TileLayout.load(work).extra.get("positions"))
    if clean_work:
        for p in (
            "raw.zarr",
            flatfield_step.FLATCORR_ZARR,
            even_blur_step.EVEN_DIR,
        ):
            shutil.rmtree(work / p, ignore_errors=True)
    return timings
