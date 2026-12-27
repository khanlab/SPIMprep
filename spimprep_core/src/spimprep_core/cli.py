"""Command-line interface: ``spimprep <step> ...``.

Settings come from the packaged defaults, WORK/config.yaml, ``--config FILE``
and flags (highest precedence). Any setting can also be given with
``--set section.key=value`` (value parsed as YAML); see ``spimprep config``.
"""

from __future__ import annotations

import argparse
import logging
import sys

import yaml

from . import __version__
from . import config as config_mod

# flag dest -> dotted config key
FLAG_KEYS = {
    "workers": "workers",
    "start_method": "start_method",
    "channels": "import.channels",
    "rescale": "import.intensity_rescaling",
    "tiles_x": "import.subset_tiles_x",
    "tiles_y": "import.subset_tiles_y",
    "z_slab": "import.z_slab",
    "allow_ome_positions": "import.positions_fallback",
    "device": "flatfield.device",
    "max_images": "flatfield.max_n_images",
    "write_corrected": "flatfield.write_corrected",
    "reg_channel": "registration_channel",
    "binning": "registration.registration_binning",
    "gains_mode": "intensity_normalization.mode",
    "fusion_backend": "fusion.backend",
    "fusion_workers": "fusion.n_workers",
    "chunk": "fusion.output_chunksize",
    "orientation": "ome_zarr.xyz_orientation",
    "ims_workers": "imaris.n_workers",
    "slab_z": "imaris.slab_z",
    "staging_dir": "imaris.staging_dir",
}


def _common(p):
    g = p.add_argument_group("common options")
    g.add_argument(
        "--config",
        action="append",
        default=[],
        metavar="FILE",
        help="YAML config file (can be repeated; later files win)",
    )
    g.add_argument(
        "--set",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="set any config key, e.g. --set fusion.dispatch=per_task",
    )
    g.add_argument(
        "-j",
        "--workers",
        type=int,
        help="worker processes (default: all cores; at most 61 on Windows)",
    )
    g.add_argument(
        "--start-method",
        choices=["auto", "fork", "spawn", "forkserver"],
        help="process start method (default: fork on Linux, spawn elsewhere)",
    )
    g.add_argument("-v", "--verbose", action="store_true")
    g.add_argument("-q", "--quiet", action="store_true")


def _events_opt(p):
    p.add_argument(
        "--events",
        metavar="FILE",
        help="append progress events to FILE as NDJSON, one JSON object per "
        "line ('-': stdout); see spimprep_core.events",
    )


def _import_opts(p):
    g = p.add_argument_group("import")
    g.add_argument(
        "--channels",
        nargs="+",
        metavar="NAME",
        help="stain names, in channel order (C00, C01, ...)",
    )
    g.add_argument(
        "--rescale", type=float, help="intensity rescaling on import (default 1.0)"
    )
    g.add_argument(
        "--tiles-x",
        nargs="+",
        type=int,
        metavar="I",
        help="only these tile indices (first index in the filenames)",
    )
    g.add_argument(
        "--tiles-y",
        nargs="+",
        type=int,
        metavar="J",
        help="only these tile indices (second index in the filenames)",
    )
    g.add_argument("--z-slab", type=int, help="z-planes per read (default 32)")
    g.add_argument(
        "--allow-ome-positions",
        action="store_const",
        const="ome",
        default=None,
        help="if measurementInfo.txt is missing or unreadable, use the tile "
        "positions in the OME metadata, which can be wrong (default: stop); the "
        "QC flags such a run",
    )


def _flatfield_opts(p):
    g = p.add_argument_group("flatfield")
    g.add_argument(
        "--device", choices=["auto", "cpu", "cuda", "mps"], help="BaSiC device"
    )
    g.add_argument(
        "--max-images", type=int, help="planes sampled per channel (default 5000)"
    )
    g.add_argument(
        "--write-corrected",
        action="store_const",
        const=True,
        default=None,
        help="write the corrected tiles to WORK/flatcorr.zarr (default: apply the "
        "flatfield on read, no copy)",
    )


def _register_opts(p):
    g = p.add_argument_group("registration")
    g.add_argument(
        "--reg-channel",
        metavar="NAME|INDEX|auto",
        help="registration channel (default: auto, scored on tile overlaps)",
    )
    g.add_argument(
        "--binning", type=int, help="registration binning in z, y and x (default 4)"
    )
    g.add_argument(
        "--no-gains", action="store_true", help="no per-tile intensity equalisation"
    )
    g.add_argument("--gains-mode", choices=["tile", "tile_z"])


def _fuse_opts(p):
    g = p.add_argument_group("fusion")
    g.add_argument("--fusion-backend", choices=["auto", "numpy", "cupy"])
    g.add_argument("--fusion-workers", type=int, help="concurrent output blocks")
    g.add_argument(
        "--chunk", type=int, help="output chunk size (z, y and x; default 256)"
    )
    g.add_argument("--orientation", help="xyz_orientation attribute (default RPI)")


def _output_opts(p):
    g = p.add_argument_group("output")
    g.add_argument(
        "--format",
        dest="formats",
        action="append",
        choices=["ome_zarr", "imaris"],
        help="output format (repeatable; default: from the output suffix, "
        ".ome.zarr or .ims). With both, OUTPUT without its suffix gets both",
    )
    _imaris_opts(p, g)


def _imaris_opts(p, g=None):
    g = g or p.add_argument_group("imaris")
    g.add_argument(
        "--ims-workers",
        type=int,
        help="processes writing the .ims (default: all cores)",
    )
    g.add_argument(
        "--slab-z",
        type=int,
        help=".ims: z-planes per pass, multiple of 64 (memory ~ slab_z * Y * X * 2 B)",
    )
    g.add_argument(
        "--staging-dir",
        metavar="DIR",
        help=".ims: write here first (local disk), then copy; 'work' = WORK/ims_staging",
    )


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="spimprep",
        description="Blaze lightsheet tiles -> flatfield-corrected, stitched "
        "OME-Zarr and/or Imaris (.ims)",
    )
    ap.add_argument("--version", action="version", version=f"spimprep {__version__}")
    sub = ap.add_subparsers(dest="command", required=True, metavar="COMMAND")

    p = sub.add_parser("watch", help="process complete Blaze folders from a shared inbox")
    p.add_argument("settings", help="watch YAML file")
    p.add_argument("--once", action="store_true", help="poll once for use with a timer")
    p.add_argument("--retry", metavar="NAME", help="retry one failed scan and exit")
    p.add_argument("--job", nargs=2, help=argparse.SUPPRESS)
    p.add_argument("-v", "--verbose", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true")

    p = sub.add_parser("run", help="whole pipeline: import, flatfield, register, fuse")
    p.add_argument("input", help="folder with the Blaze OME-TIFF files")
    p.add_argument("output", help="output: sample.ome.zarr and/or sample.ims")
    p.add_argument("--work", help="work directory (default: <output>_work)")
    p.add_argument("--no-flatfield", action="store_true")
    p.add_argument(
        "--clean-work",
        action="store_true",
        help="delete the intermediate tile zarrs at the end",
    )
    p.add_argument(
        "--reuse",
        metavar="FOLDER",
        help="fuse again with the flatfield, transforms, gains and settings saved "
        "by an earlier run of the same tiles (its <output>_spimprep folder), "
        "instead of fitting them",
    )
    for f in (
        _import_opts,
        _flatfield_opts,
        _register_opts,
        _fuse_opts,
        _output_opts,
        _events_opt,
        _common,
    ):
        f(p)

    p = sub.add_parser("import", help="Blaze OME-TIFFs -> WORK/raw.zarr + layout.json")
    p.add_argument("input")
    p.add_argument("work")
    _import_opts(p)
    _events_opt(p)
    _common(p)

    p = sub.add_parser(
        "flatfield",
        help="fit BaSiC flatfield profiles (applied on read, or written with --write-corrected)",
    )
    p.add_argument("work")
    m = p.add_mutually_exclusive_group()
    m.add_argument("--fit-only", action="store_true")
    m.add_argument("--apply-only", action="store_true")
    _flatfield_opts(p)
    _events_opt(p)
    _common(p)

    p = sub.add_parser("register", help="channel scoring, registration, tile gains")
    p.add_argument("work")
    _register_opts(p)
    _events_opt(p)
    _common(p)

    p = sub.add_parser(
        "fuse", help="fuse registered tiles into a multiscale OME-Zarr and/or .ims"
    )
    p.add_argument("work")
    p.add_argument("output", help="sample.ome.zarr and/or sample.ims")
    _fuse_opts(p)
    _output_opts(p)
    _events_opt(p)
    _common(p)

    p = sub.add_parser("convert", help="OME-Zarr ([t,]c,z,y,x uint16) -> Imaris .ims")
    p.add_argument("input", help="input OME-Zarr")
    p.add_argument("output", help="output .ims")
    p.add_argument("--level", type=int, default=0, help="OME-Zarr level to convert")
    p.add_argument(
        "--channel-names", nargs="+", help="default: the OME-Zarr's omero labels"
    )
    p.add_argument(
        "--channel-colors",
        nargs="+",
        metavar="RRGGBB",
        help="hex colours (default: red, green, blue, ...)",
    )
    _imaris_opts(p)
    _events_opt(p)
    _common(p)

    p = sub.add_parser(
        "qc",
        help="stitching QC of a work directory: checks (WORK/qc/summary.json) "
        "and an HTML report",
    )
    p.add_argument("work")
    p.add_argument(
        "report",
        nargs="?",
        help="HTML report path (default: WORK/qc/report.html)",
    )
    p.add_argument(
        "--fused",
        metavar="PATH",
        help="fused image (.ome.zarr or .ims; default: the output the fuse step wrote)",
    )
    p.add_argument("--no-report", action="store_true", help="checks only")
    p.add_argument("--title", help="report title (default: the work folder's name)")
    p.add_argument(
        "--strict",
        action="store_true",
        help="exit with status 3 when a check is flagged",
    )
    _events_opt(p)
    _common(p)

    p = sub.add_parser(
        "update",
        help="update spimprep to the latest release (from PyPI)",
        description="Look up the latest release on PyPI and update this "
        "installation (uv tool or pip). Containers and source checkouts get "
        "instructions instead. A once-a-day check also prints a notice when a "
        "newer release exists; set SPIMPREP_NO_UPDATE_CHECK=1 to turn it off.",
    )
    m = p.add_mutually_exclusive_group()
    m.add_argument(
        "--check", action="store_true", help="only report whether one is available"
    )
    m.add_argument(
        "--dry-run", action="store_true", help="print the update command, don't run it"
    )
    p.add_argument("-v", "--verbose", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true")

    p = sub.add_parser(
        "serve",
        help="local helper for the SPIM QC site (folders, checks, runs, updates)",
        description="Start a helper on 127.0.0.1 that the SPIM QC site can use to "
        "browse folders, read files, check acquisitions, run spimprep and update "
        "it on this computer. "
        "Prints a link with a new token; every request needs that token. "
        "Settings: serve.yaml (system-wide, then per user), --config, then flags; "
        "see --print-config.",
    )
    p.add_argument(
        "--port",
        type=int,
        help="first port to try (default 8765; the next free one up to +10 is used)",
    )
    p.add_argument(
        "--allow-origin",
        dest="allow_origins",
        action="append",
        metavar="URL",
        help="also allow this site, e.g. https://example.org (repeatable)",
    )
    p.add_argument(
        "--root",
        dest="roots",
        action="append",
        metavar="DIR",
        help="only give access to these folders (repeatable; default: all files "
        "you can read)",
    )
    p.add_argument("--max-runs", type=int, help="runs at the same time (default 1)")
    p.add_argument(
        "--work-root",
        metavar="DIR",
        help="runs' work folders go here (<DIR>/<output name>_work), e.g. a fast "
        "local disk when the output is on a network drive (default: next to the "
        "output)",
    )
    p.add_argument(
        "--keep-work",
        dest="clean_work",
        action="store_const",
        const=False,
        help="keep the intermediate zarrs of runs by default (default: delete "
        "them at the end of a run)",
    )
    p.add_argument(
        "--queue",
        choices=["manual", "auto"],
        help="manual (default): queued runs wait until the queue is started from "
        "the site; auto: runs start as soon as they are queued",
    )
    p.add_argument("--site-url", help="page the printed link opens")
    p.add_argument("--config", metavar="FILE", help="settings file (serve.yaml)")
    p.add_argument(
        "--open",
        dest="open_browser",
        action="store_const",
        const=True,
        help="open the link in the default browser",
    )
    p.add_argument(
        "--print-config",
        action="store_true",
        help="print the resolved settings and where they came from, then exit",
    )
    p.add_argument("-v", "--verbose", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true")

    p = sub.add_parser("config", help="print the resolved configuration (YAML)")
    p.add_argument("work", nargs="?", help="work directory (adds its config.yaml)")
    _common(p)
    return ap


def resolve_config(args) -> dict:
    overrides = {}
    for dest, key in FLAG_KEYS.items():
        v = getattr(args, dest, None)
        if v is None:
            continue
        if dest == "binning":
            v = {"z": v, "y": v, "x": v}
        elif dest == "chunk":
            v = {"z": v, "y": v, "x": v}
        elif dest == "reg_channel" and str(v).isdigit():
            v = int(v)
        overrides[key] = v
    if getattr(args, "no_gains", False):
        overrides["intensity_normalization.enabled"] = False
    if getattr(args, "no_flatfield", False):
        overrides["flatfield.enabled"] = False
    for expr in args.set:
        k, v = config_mod.parse_set(expr)
        overrides[k] = v
    work = getattr(args, "work", None)
    if args.command in ("import", "run", "convert"):
        work = None  # a fresh import starts from the defaults
    saved = None
    if getattr(args, "reuse", None):
        from .runfiles import saved_config

        saved = saved_config(args.reuse)
    return config_mod.load(
        work=work, config_files=args.config, overrides=overrides, saved=saved
    )


def setup_logging(args) -> None:
    level = (
        logging.DEBUG
        if args.verbose
        else logging.WARNING if args.quiet else logging.INFO
    )
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s %(message)s",
        datefmt="%H:%M:%S",
        stream=sys.stderr,
    )
    logging.getLogger("spimprep").setLevel(level)


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    setup_logging(args)
    from . import update

    if args.command == "update":
        return update.run_update(check_only=args.check, dry_run=args.dry_run)
    if args.command == "watch":
        from . import watch

        return watch.run(args)
    update.notice()
    if args.command == "serve":
        from . import serve

        keys = (
            "port",
            "allow_origins",
            "roots",
            "max_runs",
            "site_url",
            "open_browser",
            "work_root",
            "clean_work",
            "queue",
        )
        overrides = {k: getattr(args, k) for k in keys if getattr(args, k) is not None}
        return serve.run(args.config, overrides, print_config=args.print_config)
    from . import events

    with events.session(getattr(args, "events", None)):
        return _run_command(args)


def _run_command(args) -> int:
    cfg = resolve_config(args)
    from . import pipeline

    if args.command == "config":
        sys.stdout.write(yaml.safe_dump(cfg, sort_keys=False))
    elif args.command == "run":
        pipeline.run_all(
            args.input,
            args.output,
            cfg,
            work=args.work,
            clean_work=args.clean_work,
            formats=args.formats,
            reuse=args.reuse,
        )
    elif args.command == "import":
        pipeline.run_import(args.input, args.work, cfg)
    elif args.command == "flatfield":
        pipeline.run_flatfield(
            args.work, cfg, fit=not args.apply_only, apply=not args.fit_only
        )
    elif args.command == "register":
        pipeline.run_register(args.work, cfg)
    elif args.command == "fuse":
        pipeline.run_fuse(args.work, args.output, cfg, formats=args.formats)
    elif args.command == "qc":
        summary = pipeline.run_qc(
            args.work,
            report=False if args.no_report else args.report,
            cfg=cfg,
            fused=args.fused,
            title=args.title,
        )
        sys.stdout.write(
            f"{summary['status']}: {summary['n_flags']} flagged"
            + (f" ({', '.join(summary['flags'])})" if summary["flags"] else "")
            + (f"\nreport: {summary['report']}" if summary.get("report") else "")
            + "\n"
        )
        if args.strict and summary["status"] != "pass":
            return 3
    elif args.command == "convert":
        pipeline.run_convert(
            args.input,
            args.output,
            cfg,
            channels=args.channel_names,
            colors=args.channel_colors,
            level=args.level,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
