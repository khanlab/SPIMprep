"""What ``spimprep serve`` runs: the browserlink adapter for spimprep.

The helper itself (server, security, files, queue, events, cancel, update) is
the browserlink package; this module says what is specific to spimprep: the
acquisition check, ``spimprep run`` requests and commands, the Blaze folder
hints, QC, and updates from PyPI.
"""

from __future__ import annotations

import json
import os
import sys
import threading
import time
from pathlib import Path

from browserlink.adapter import Adapter, RequestError

from .. import __version__
from . import check as check_mod
from . import paths as paths_mod
from . import sysinfo
from .config import DEFAULT_ORIGINS, DEFAULT_SITE_URL

# Share of the whole run per step, from the whole-brain run in PR #94
# (import 32, flatfield 9, register 13, fuse 21, qc 3 min): for `fraction`.
STEP_WEIGHTS = {
    "import": 0.41,
    "flatfield": 0.12,
    "register": 0.17,
    "fuse": 0.27,
    "qc": 0.03,
}

# fields of a run request
REQUEST_KEYS = {"input", "output", "formats", "channels", "work", "clean_work", "set"}
# fields of a run record (and of the run in GET /api/runs) besides the core ones
RECORD_KEYS = ("input", "output", "outputs", "formats", "channels", "work")


# ---- the request ---------------------------------------------------------------


def known_key(defaults: dict, dotted: str) -> bool:
    d = defaults
    for part in dotted.split("."):
        if not isinstance(d, dict) or part not in d:
            return False
        d = d[part]
    return True


def work_for(output, work_root=None) -> str:
    """A run's work folder: <work_root>/<output name>_work, or next to the output."""
    from .. import pipeline

    default = pipeline.default_work_dir(output)
    return str(Path(work_root) / default.name) if work_root else str(default)


def prepare(req: dict, roots, check_fn, defaults: dict | None = None) -> dict:
    """Validate a POST /api/runs body; the normalized request.

    check_fn(input, output, work, formats, channels) is the /api/check answer.
    Paths go through paths.resolve (roots, absolute). defaults: the helper's
    ``work_root`` and ``clean_work``, for requests without them."""
    from .. import config as config_mod
    from .. import pipeline

    unknown = set(req) - REQUEST_KEYS
    if unknown:
        raise RequestError(
            422,
            "bad_field",
            f"unknown field(s) {sorted(unknown)}; known: {sorted(REQUEST_KEYS)}",
            sorted(unknown)[0],
        )
    input_dir = paths_mod.resolve(req.get("input"), roots, "input")
    if not os.path.isdir(input_dir):
        raise RequestError(404, "not_found", f"no such folder: {input_dir}", "input")
    if not req.get("output"):
        raise RequestError(422, "missing", "output is required", "output")
    output = paths_mod.resolve(req["output"], roots, "output")
    work = req.get("work")
    if work is not None:
        work = paths_mod.resolve(work, roots, "work")
    formats = req.get("formats")
    if formats is not None:
        if (
            not isinstance(formats, list)
            or not formats
            or not set(formats) <= set(pipeline.FORMATS)
        ):
            raise RequestError(
                422,
                "bad_value",
                f"formats must be a list of {list(pipeline.FORMATS)} (or null)",
                "formats",
            )
        formats = [f for f in pipeline.FORMATS if f in formats]
    elif pipeline._split_suffix(output)[1] is None:
        raise RequestError(
            422,
            "bad_value",
            "output must end with .ome.zarr or .ims (or give formats)",
            "output",
        )
    channels = req.get("channels")
    if channels is not None and not (
        isinstance(channels, list)
        and channels
        and all(isinstance(c, str) and c.strip() for c in channels)
    ):
        raise RequestError(
            422, "bad_value", "channels must be a list of names", "channels"
        )
    defaults = defaults or {}
    clean_work = req.get("clean_work")
    if clean_work is None:
        clean_work = bool(defaults.get("clean_work", False))
    if not isinstance(clean_work, bool):
        raise RequestError(
            422, "bad_value", "clean_work must be true or false", "clean_work"
        )
    sets = req.get("set") or {}
    if not isinstance(sets, dict):
        raise RequestError(
            422, "bad_value", "set must be an object of config keys", "set"
        )
    known = config_mod.defaults()
    bad = [k for k in sets if not isinstance(k, str) or not known_key(known, k)]
    if bad:
        raise RequestError(
            422,
            "unknown_key",
            f"unknown config key(s): {', '.join(map(str, bad))} "
            "(see `spimprep config`)",
            "set",
        )

    outputs = {k: str(v) for k, v in pipeline.output_paths(output, formats).items()}
    for p in outputs.values():
        if os.path.exists(p):
            raise RequestError(422, "exists", f"the output exists: {p}", "output")
    work = work or work_for(output, defaults.get("work_root"))

    from ..io.blaze import allow_ome_positions

    try:
        allow_ome = allow_ome_positions(
            {"positions_fallback": sets.get("import.positions_fallback")}
        )
    except ValueError as e:
        raise RequestError(422, "bad_value", str(e), "set") from None
    extra = {"allow_ome": True} if allow_ome else {}
    result = check_fn(input_dir, output, work, list(outputs), channels, **extra)
    errors = [p for p in result["problems"] if p["level"] == "error"]
    if not result["ok"] or errors:
        text = "; ".join(p["text"] for p in errors) or "the input can't be read"
        raise RequestError(
            422, "check_failed", text, "input", problems=result["problems"]
        )
    return {
        "input": input_dir,
        "output": output,
        "outputs": outputs,
        "formats": formats,
        "channels": channels,
        "work": work,
        "clean_work": clean_work,
        "set": sets,
        "acquisition": result.get("acquisition"),
        "problems": result["problems"],
        "recent": [input_dir],
    }


def run_args(p: dict, events_file) -> list[str]:
    """`spimprep run` arguments (after the program) for a prepared request."""
    args = ["run", p["input"], p["output"], "--work", p["work"]]
    for f in p["formats"] or []:
        args += ["--format", f]
    if p["channels"]:
        args += ["--channels", *p["channels"]]
    if p["clean_work"]:
        args.append("--clean-work")
    for k, v in p["set"].items():
        args += ["--set", f"{k}={json.dumps(v)}"]  # JSON is YAML
    if events_file is not None:
        args += ["--events", str(events_file)]
    return args


def check_acquisition(
    input_dir, output, work, formats, channels, allow_ome=False
) -> dict:
    return check_mod.check_acquisition(
        input_dir,
        output=output,
        work=work,
        formats=formats,
        channels=channels,
        allow_ome=allow_ome,
    )


# ---- updates -----------------------------------------------------------------------


class Updater:
    """spimprep's updates (``spimprep_core.update``) for the helper's
    ``/api/update``. Looks the functions up at every call (tests patch them)."""

    def __init__(self):
        self._thread = None

    def status(self) -> dict:
        from .. import update

        return update.status()

    def resolve(self, cmd: list[str]) -> list[str]:
        from .. import update

        return update.resolve(cmd)

    def run_after_exit(self, cmd: list[str]) -> None:
        from .. import update

        update.run_after_exit(cmd)

    def cached_latest(self) -> str | None:
        """From the update check's cache; refreshed in the background when stale."""
        from .. import update

        cached = update._read_cache()
        if os.environ.get(update.NO_CHECK_ENV, "").strip() in ("", "0") and (
            time.time() - cached.get("checked", 0) > update.CHECK_EVERY_S
        ):
            if self._thread is None or not self._thread.is_alive():
                latest = cached.get("latest")
                self._thread = threading.Thread(
                    target=lambda: update._write_cache(
                        update.latest_version(timeout=3) or latest
                    ),
                    daemon=True,
                )
                self._thread.start()
        return cached.get("latest")


# ---- the adapter ---------------------------------------------------------------------


class SpimprepAdapter(Adapter):
    name = "spimprep"
    serve_command = "spimprep serve"
    app_dir = "spimprep"
    default_origins = DEFAULT_ORIGINS
    default_site_url = DEFAULT_SITE_URL
    step_weights = STEP_WEIGHTS
    run_env_defaults = {"SPIMPREP_NO_UPDATE_CHECK": "1"}  # noqa: RUF012

    def __init__(self, program: list[str] | None = None, updater=None):
        super().__init__()
        # the subprocess: this Python, so it is the same install as the helper
        self.program = program or [sys.executable, "-m", "spimprep_core.cli"]
        self.updater = updater if updater is not None else Updater()

    def version(self) -> str:
        return __version__

    def version_fields(self) -> dict:
        return {"spimprep_version": __version__}

    def features(self, gpus: list) -> list[str]:
        return sysinfo.features(gpus)

    def cpus(self) -> int:
        from ..config import available_cpus

        return available_cpus()

    # ---- folders -------------------------------------------------------------------

    def dir_entry_fields(self, path: str) -> dict:
        return {"blaze": paths_mod.has_blaze_files(path)}

    def listing_fields(self, path: str, file_names: list[str]) -> dict:
        return {"blaze": any(paths_mod.is_blaze_name(n) for n in file_names)}

    # ---- requests ------------------------------------------------------------------

    def check(self, req: dict, roots) -> tuple[dict, list[str]]:
        input_dir = paths_mod.resolve(req.get("input"), roots, "input")
        if not os.path.isdir(input_dir):
            raise RequestError(
                404, "not_found", f"no such folder: {input_dir}", "input"
            )
        output = req.get("output")
        if output is not None:
            output = paths_mod.resolve(output, roots, "output")
        work = req.get("work")
        if work is not None:
            work = paths_mod.resolve(work, roots, "work")
        formats = req.get("formats")
        if formats is not None and (
            not isinstance(formats, list)
            or not set(formats) <= set(check_mod.OUTPUT_RATIO)
        ):
            raise RequestError(
                422,
                "bad_value",
                f"formats must be a list of {sorted(check_mod.OUTPUT_RATIO)}",
                "formats",
            )
        channels = req.get("channels")
        if channels is not None and not (
            isinstance(channels, list) and all(isinstance(c, str) for c in channels)
        ):
            raise RequestError(
                422, "bad_value", "channels must be a list of names", "channels"
            )
        result = check_acquisition(input_dir, output, work, formats, channels)
        return result, [input_dir]

    def prepare(self, req: dict, roots, defaults: dict) -> dict:
        return prepare(req, roots, check_acquisition, defaults)

    def command(self, prepared: dict, events_file: Path):
        args = run_args(prepared, events_file)
        return self.program + args, ["spimprep", *args]

    def prepared_claims(self, prepared: dict) -> set[str]:
        return set(prepared["outputs"].values()) | {prepared["work"]}

    def claims(self, rec: dict) -> set[str]:
        return set(rec["outputs"].values()) | {rec["work"]}

    def record_fields(self, prepared: dict) -> dict:
        return {
            "request": {k: prepared[k] for k in REQUEST_KEYS},
            **{k: prepared[k] for k in RECORD_KEYS},
            "spimprep_version": __version__,
        }

    def view_fields(self, rec: dict) -> dict:
        return {
            **{k: rec[k] for k in RECORD_KEYS},
            "spimprep_version": rec["spimprep_version"],
        }

    # ---- results --------------------------------------------------------------------

    def qc_summary(self, rec: dict) -> dict | None:
        from ..qc import SUMMARY_JSON

        f = Path(rec["work"]) / "qc" / SUMMARY_JSON
        if not f.is_file():
            return None
        return json.loads(f.read_text(encoding="utf-8"))

    def qc_report(self, rec: dict) -> Path | None:
        summary = self.qc_summary(rec)
        if summary is None:
            raise RequestError(404, "no_qc", f"no QC for run {rec['id']} yet")
        report = summary.get("report")
        return Path(report) if report else None
