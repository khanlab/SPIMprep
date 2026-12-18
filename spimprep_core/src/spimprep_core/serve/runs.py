"""Runs of ``spimprep serve``: validate, queue, start, follow, cancel, and
recover after a restart of the helper (docs/helper-api.md, "Runs").

Every run has a folder in the user's state folder (``<state>/runs/<id>/``):

- ``run.json``: the record (request, command, pid, state, times);
- ``events.ndjson``: its events. The helper writes ``state`` and ``note``
  events there; the ``spimprep run --events`` subprocess appends its own
  (steps, progress, log, qc, and its final ``state``). The helper only writes
  while the subprocess isn't running, so the two never write at once. A
  line's number (from 1) is its ``seq``;
- ``output.log``: the subprocess's stdout and stderr.

The queue: in ``manual`` mode (the default of ``spimprep serve``) it starts
paused; queued runs wait until it is started (``POST /api/queue``), then run in
order, and it pauses again once nothing is queued or running. Pausing lets
running runs finish but starts no new ones. In ``auto`` mode runs start as soon
as they are queued.

States: ``queued`` -> ``running`` -> ``done`` | ``failed`` | ``cancelled``, and
``interrupted`` when the helper stopped while the run ran (on Ctrl+C the
helper stops its runs; after a crash a run whose process is gone is found on
the next start). A run that still runs after a crash of the helper is followed
again (its pid and start time are in run.json).
"""

from __future__ import annotations

import datetime
import json
import logging
import os
import secrets
import subprocess
import sys
import threading
import time
from pathlib import Path

from .. import __version__
from . import procs

log = logging.getLogger("spimprep.serve")

QUEUED, RUNNING = "queued", "running"
DONE, FAILED, CANCELLED, INTERRUPTED = "done", "failed", "cancelled", "interrupted"
FINISHED = (DONE, FAILED, CANCELLED, INTERRUPTED)
ACTIVE = (QUEUED, RUNNING)

RECORD = "run.json"
EVENTS = "events.ndjson"
OUTPUT_LOG = "output.log"
CANCEL_GRACE_S = 30.0
POLL_S = 0.25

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


class RunError(Exception):
    """A request that can't be queued (-> an HTTP error)."""

    def __init__(self, status: int, code: str, message: str, field=None, problems=None):
        super().__init__(message)
        self.status, self.code, self.field, self.problems = (
            status,
            code,
            field,
            problems,
        )


def utcnow() -> str:
    return (
        datetime.datetime.now(datetime.timezone.utc)
        .isoformat(timespec="seconds")
        .replace("+00:00", "Z")
    )


def new_id() -> str:
    return datetime.datetime.now().strftime("r-%Y%m%d-%H%M%S-") + secrets.token_hex(2)


def _write_json(path: Path, obj) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1), encoding="utf-8")
    os.replace(tmp, path)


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
    Paths go through serve.paths.resolve (roots, absolute). defaults: the
    helper's ``work_root`` and ``clean_work``, for requests without them."""
    from .. import config as config_mod
    from .. import pipeline
    from . import paths as paths_mod

    unknown = set(req) - REQUEST_KEYS
    if unknown:
        raise RunError(
            422,
            "bad_field",
            f"unknown field(s) {sorted(unknown)}; known: {sorted(REQUEST_KEYS)}",
            sorted(unknown)[0],
        )
    input_dir = paths_mod.resolve(req.get("input"), roots, "input")
    if not os.path.isdir(input_dir):
        raise RunError(404, "not_found", f"no such folder: {input_dir}", "input")
    if not req.get("output"):
        raise RunError(422, "missing", "output is required", "output")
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
            raise RunError(
                422,
                "bad_value",
                f"formats must be a list of {list(pipeline.FORMATS)} (or null)",
                "formats",
            )
        formats = [f for f in pipeline.FORMATS if f in formats]
    elif pipeline._split_suffix(output)[1] is None:
        raise RunError(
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
        raise RunError(422, "bad_value", "channels must be a list of names", "channels")
    defaults = defaults or {}
    clean_work = req.get("clean_work")
    if clean_work is None:
        clean_work = bool(defaults.get("clean_work", False))
    if not isinstance(clean_work, bool):
        raise RunError(
            422, "bad_value", "clean_work must be true or false", "clean_work"
        )
    sets = req.get("set") or {}
    if not isinstance(sets, dict):
        raise RunError(422, "bad_value", "set must be an object of config keys", "set")
    known = config_mod.defaults()
    bad = [k for k in sets if not isinstance(k, str) or not known_key(known, k)]
    if bad:
        raise RunError(
            422,
            "unknown_key",
            f"unknown config key(s): {', '.join(map(str, bad))} "
            "(see `spimprep config`)",
            "set",
        )

    outputs = {k: str(v) for k, v in pipeline.output_paths(output, formats).items()}
    for p in outputs.values():
        if os.path.exists(p):
            raise RunError(422, "exists", f"the output exists: {p}", "output")
    work = work or work_for(output, defaults.get("work_root"))

    result = check_fn(input_dir, output, work, list(outputs), channels)
    errors = [p for p in result["problems"] if p["level"] == "error"]
    if not result["ok"] or errors:
        text = "; ".join(p["text"] for p in errors) or "the input can't be read"
        raise RunError(422, "check_failed", text, "input", problems=result["problems"])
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


# ---- events --------------------------------------------------------------------


class EventsReader:
    """Reads an events file incrementally (whole lines only)."""

    def __init__(self, path: Path):
        self.path = path
        self.offset = 0
        self.seq = 0

    def read_new(self) -> list[tuple[int, dict]]:
        try:
            with open(self.path, "rb") as f:
                f.seek(self.offset)
                data = f.read()
        except FileNotFoundError:
            return []
        end = data.rfind(b"\n")
        if end < 0:
            return []
        out = []
        for line in data[: end + 1].splitlines():
            self.seq += 1
            line = line.strip()
            if not line:
                out.append((self.seq, {"type": "blank"}))
                continue
            try:
                ev = json.loads(line)
            except ValueError:
                ev = {"type": "unreadable", "text": line.decode("utf-8", "replace")}
            out.append((self.seq, ev))
        self.offset += end + 1
        return out


class Progress:
    """What a run's events say: step, fraction, timings, QC, last state."""

    def __init__(self):
        self.open_steps: list[str] = []
        self.steps: dict[str, dict] = {}
        self.step_fraction: dict[str, float] = {}
        self.qc = None
        self.state = None
        self.error = None
        self.notes: list[dict] = []

    def add(self, ev: dict) -> None:
        typ = ev.get("type")
        if typ == "step":
            name, status = ev.get("step"), ev.get("status")
            if status == "start":
                self.open_steps.append(name)
                self.step_fraction[name] = 0.0
            else:
                if name in self.open_steps:
                    self.open_steps.remove(name)
                if status == "end":
                    self.step_fraction[name] = 1.0
                info = {"seconds": ev.get("seconds")}
                if status == "failed":
                    info["error"] = ev.get("error")
                self.steps[name] = info
        elif typ == "progress":
            total = ev.get("total") or 0
            if total > 0:
                self.step_fraction[ev.get("step")] = min(1.0, ev["done"] / total)
        elif typ == "qc":
            self.qc = {k: v for k, v in ev.items() if k not in ("t", "type", "seq")}
        elif typ == "state":
            self.state = ev.get("state")
            if ev.get("error"):
                self.error = ev["error"]
        elif typ == "note":
            self.notes.append({"t": ev.get("t"), "message": ev.get("message")})

    @property
    def step(self) -> str | None:
        return self.open_steps[-1] if self.open_steps else None

    def fraction(self) -> float:
        done = sum(
            w * min(1.0, self.step_fraction.get(s, 0.0))
            for s, w in STEP_WEIGHTS.items()
        )
        return round(done / sum(STEP_WEIGHTS.values()), 3)


# ---- runs ----------------------------------------------------------------------


class Run:
    def __init__(self, folder: Path, record: dict):
        self.folder = folder
        self.rec = record
        self.reader = EventsReader(folder / EVENTS)
        self.progress = Progress()
        self.proc: subprocess.Popen | None = None
        self.cancel_requested = False
        self.stop_reason = None  # set when the helper stops it (-> interrupted)
        self.finished = threading.Event()
        if record["state"] in FINISHED:
            self.finished.set()

    @property
    def id(self) -> str:
        return self.rec["id"]

    @property
    def state(self) -> str:
        return self.rec["state"]

    @property
    def events_file(self) -> Path:
        return self.folder / EVENTS

    def save(self) -> None:
        _write_json(self.folder / RECORD, self.rec)

    def catch_up(self) -> None:
        for _, ev in self.reader.read_new():
            self.progress.add(ev)

    def append_event(self, type: str, **fields) -> None:
        """A helper event (only while no subprocess writes to the file)."""
        from ..events import now

        line = json.dumps({"t": now(), "type": type, **fields}, default=str)
        with open(self.events_file, "a", encoding="utf-8") as f:
            f.write(line + "\n")

    def view(self, position: int | None = None) -> dict:
        self.catch_up()
        r = self.rec
        p = self.progress
        out = {
            "id": r["id"],
            "state": r["state"],
            "input": r["input"],
            "output": r["output"],
            "outputs": r["outputs"],
            "formats": r["formats"],
            "channels": r["channels"],
            "work": r["work"],
            "created": r["created"],
            "started": r.get("started"),
            "finished": r.get("finished"),
            "step": p.step if r["state"] == RUNNING else None,
            "fraction": 1.0 if r["state"] == DONE else p.fraction(),
            "step_fraction": (
                p.step_fraction.get(p.step)
                if p.step and r["state"] == RUNNING
                else None
            ),
            "steps": p.steps,
            "qc": p.qc,
            "error": r.get("error"),
            "exit_code": r.get("exit_code"),
            "notes": p.notes,
            "last_seq": self.reader.seq,
            "command": r["command"],
            "spimprep_version": r["spimprep_version"],
        }
        if position is not None:
            out["position"] = position
        return out


class RunManager:
    """The queue and the running subprocesses. Thread-safe."""

    def __init__(
        self,
        state_root: Path,
        max_runs: int = 1,
        program: list[str] | None = None,
        cancel_grace: float = CANCEL_GRACE_S,
        env: dict | None = None,
        queue_mode: str = "auto",
    ):
        self.dir = Path(state_root) / "runs"
        self.max_runs = max(1, int(max_runs))
        # the subprocess: this Python, so it is the same install as the helper
        self.program = program or [sys.executable, "-m", "spimprep_core.cli"]
        self.cancel_grace = cancel_grace
        self.env = env
        self.lock = threading.RLock()
        self.runs: dict[str, Run] = {}
        self.queue: list[str] = []
        self.closing = False
        self.queue_mode = queue_mode
        self.paused = queue_mode == "manual"

    # ---- start-up ---------------------------------------------------------------

    def load(self) -> dict:
        """Read the run records; re-queue queued runs, mark lost running runs
        interrupted, follow running runs whose process still runs. Returns
        counts for the start-up message."""
        counts = {"queued": 0, "interrupted": 0, "followed": 0}
        if not self.dir.is_dir():
            return counts
        records = []
        for folder in self.dir.iterdir():
            f = folder / RECORD
            if not f.is_file():
                continue
            try:
                rec = json.loads(f.read_text(encoding="utf-8"))
                records.append((rec.get("order", 0), rec["created"], folder, rec))
            except (OSError, ValueError, KeyError) as e:
                log.warning("skipping run record %s: %s", f, e)
        records.sort(key=lambda r: (r[0], r[1]))
        restarted = utcnow()
        with self.lock:
            for _, _, folder, rec in records:
                run = Run(folder, rec)
                run.catch_up()
                self.runs[run.id] = run
                if rec["state"] == QUEUED:
                    run.append_event(
                        "note",
                        message=f"queued again after the helper restarted at {restarted}",
                    )
                    self.queue.append(run.id)
                    counts["queued"] += 1
                elif rec["state"] == RUNNING:
                    if procs.same_process(rec.get("pid"), rec.get("pid_token")):
                        threading.Thread(
                            target=self._watch_adopted, args=(run,), daemon=True
                        ).start()
                        counts["followed"] += 1
                    else:
                        self._finish(run, None, lost=True)
                        if run.state == INTERRUPTED:
                            counts["interrupted"] += 1
            self._schedule()
        return counts

    # ---- requests ---------------------------------------------------------------

    def next_order(self) -> int:
        return max((r.rec.get("order", 0) for r in self.runs.values()), default=0) + 1

    def submit(self, prepared: dict) -> dict:
        with self.lock:
            if self.closing:
                raise RunError(409, "stopping", "the helper is stopping")
            mine = set(prepared["outputs"].values()) | {prepared["work"]}
            for other in self.runs.values():
                if other.state not in ACTIVE:
                    continue
                theirs = set(other.rec["outputs"].values()) | {other.rec["work"]}
                if mine & theirs:
                    raise RunError(
                        409,
                        "conflict",
                        f"run {other.id} ({other.state}) writes to the same "
                        f"output or work folder: {', '.join(sorted(mine & theirs))}",
                        "output",
                    )
            rid = new_id()
            while rid in self.runs:
                rid = new_id()
            folder = self.dir / rid
            folder.mkdir(parents=True)
            args = run_args(prepared, folder / EVENTS)
            rec = {
                "id": rid,
                "order": self.next_order(),
                "state": QUEUED,
                "request": {k: prepared[k] for k in REQUEST_KEYS},
                **{
                    k: prepared[k]
                    for k in ("input", "output", "outputs", "formats", "channels")
                },
                "work": prepared["work"],
                "argv": self.program + args,
                "command": ["spimprep", *args],
                "created": utcnow(),
                "started": None,
                "finished": None,
                "pid": None,
                "pid_token": None,
                "exit_code": None,
                "error": None,
                "spimprep_version": __version__,
            }
            run = Run(folder, rec)
            run.save()
            run.append_event("state", state=QUEUED)
            for p in prepared.get("problems") or []:
                run.append_event("note", message=f"{p['level']}: {p['text']}")
            self.runs[rid] = run
            self.queue.append(rid)
            self._schedule()
            return self.view(rid)

    def get(self, rid: str) -> Run:
        with self.lock:
            run = self.runs.get(rid)
        if run is None:
            raise RunError(404, "not_found", f"no such run: {rid}")
        return run

    def view(self, rid: str) -> dict:
        with self.lock:
            run = self.get(rid)
            pos = self.queue.index(rid) if rid in self.queue else None
            return run.view(pos)

    def list(self) -> list[dict]:
        with self.lock:
            ids = sorted(
                self.runs, key=lambda r: self.runs[r].rec.get("order", 0), reverse=True
            )
            return [self.view(r) for r in ids]

    def active(self) -> list[Run]:
        with self.lock:
            return [r for r in self.runs.values() if r.state == RUNNING]

    def cancel(self, rid: str) -> dict:
        with self.lock:
            run = self.get(rid)
            if run.state == QUEUED:
                self.queue.remove(rid)
                run.append_event("state", state=CANCELLED)
                run.rec.update(state=CANCELLED, finished=utcnow())
                run.save()
                run.finished.set()
                return self.view(rid)
            if run.state != RUNNING:
                raise RunError(409, "finished", f"run {rid} has already {run.state}")
            if not run.cancel_requested:
                run.cancel_requested = True
                self._stop(run)
            return self.view(rid)

    # ---- the queue -----------------------------------------------------------------

    def queue_view(self) -> dict:
        with self.lock:
            return {
                "mode": self.queue_mode,
                "paused": self.paused,
                "queued": len(self.queue),
                "running": len(self.active()),
            }

    def set_paused(self, paused: bool) -> dict:
        """Start (False) or pause (True) the queue. Pausing starts no new runs;
        running ones go on."""
        with self.lock:
            if self.closing and not paused:
                raise RunError(409, "stopping", "the helper is stopping")
            self.paused = bool(paused)
            log.info("queue %s", "paused" if paused else "started")
            self._schedule()
            return self.queue_view()

    # ---- scheduling ---------------------------------------------------------------

    def _schedule(self) -> None:
        with self.lock:
            if self.closing:
                return
            while not self.paused and self.queue and len(self.active()) < self.max_runs:
                self._start(self.runs[self.queue.pop(0)])
            # manual: the queue ran out, so the next runs wait for a new start
            if (
                self.queue_mode == "manual"
                and not self.paused
                and not self.queue
                and not self.active()
            ):
                self.paused = True
                log.info("queue finished; paused")

    def _start(self, run: Run) -> None:
        run.append_event("state", state=RUNNING)
        env = dict(os.environ if self.env is None else self.env)
        env.setdefault("SPIMPREP_NO_UPDATE_CHECK", "1")
        env["PYTHONUNBUFFERED"] = "1"
        try:
            with open(run.folder / OUTPUT_LOG, "ab") as out:
                proc = subprocess.Popen(
                    run.rec["argv"],
                    stdin=subprocess.DEVNULL,
                    stdout=out,
                    stderr=subprocess.STDOUT,
                    cwd=str(run.folder),
                    env=env,
                    **procs.popen_kwargs(),
                )
        except OSError as e:
            run.rec.update(started=utcnow(), state=RUNNING)
            self._finish(run, None, error=f"could not start spimprep: {e}")
            return
        run.proc = proc
        run.rec.update(
            state=RUNNING,
            started=utcnow(),
            pid=proc.pid,
            pid_token=procs.start_token(proc.pid),
        )
        run.save()
        log.info("run %s started (pid %d)", run.id, proc.pid)
        threading.Thread(target=self._wait, args=(run,), daemon=True).start()

    def _wait(self, run: Run) -> None:
        rc = run.proc.wait()
        with self.lock:
            self._finish(run, rc)
            self._schedule()

    def _watch_adopted(self, run: Run) -> None:
        """A run started by an earlier helper: watch its pid until it ends."""
        pid, token = run.rec.get("pid"), run.rec.get("pid_token")
        while procs.same_process(pid, token):
            time.sleep(1.0)
        with self.lock:
            self._finish(run, None)
            self._schedule()

    def _stop(self, run: Run) -> None:
        pid = run.rec.get("pid")
        if not pid:
            return
        procs.terminate_group(pid)

        def force():
            if not run.finished.wait(self.cancel_grace):
                log.warning(
                    "run %s didn't stop in %.0f s: killing it",
                    run.id,
                    self.cancel_grace,
                )
                procs.kill_group(pid)

        threading.Thread(target=force, daemon=True).start()

    def _finish(self, run: Run, rc, lost: bool = False, error: str | None = None):
        """The subprocess ended (rc None: not our child, or never started)."""
        if run.state in FINISHED:
            return
        run.catch_up()
        p = run.progress
        if run.cancel_requested:
            state, err = CANCELLED, None
        elif run.stop_reason:
            state, err = INTERRUPTED, run.stop_reason
        elif error:
            state, err = FAILED, error
        elif rc == 0 or (rc is None and p.state == DONE):
            state, err = DONE, None
        elif rc is None and p.state == FAILED:
            state, err = FAILED, p.error
        elif rc is None:
            state = INTERRUPTED
            err = (
                "the helper stopped while this run ran"
                if lost
                else "the run's process ended without a result"
            )
        else:
            state = FAILED
            err = p.error if p.state == FAILED else self._exit_message(run, rc)
        if p.state != state:
            run.append_event("state", state=state, **({"error": err} if err else {}))
            run.catch_up()
        run.rec.update(
            state=state,
            finished=utcnow(),
            exit_code=rc,
            error=err,
        )
        run.save()
        run.finished.set()
        log.info("run %s %s%s", run.id, state, f": {err}" if err else "")

    @staticmethod
    def _exit_message(run: Run, rc: int) -> str:
        msg = f"spimprep exited with code {rc}"
        try:
            tail = (
                (run.folder / OUTPUT_LOG)
                .read_text(encoding="utf-8", errors="replace")
                .splitlines()[-3:]
            )
        except OSError:
            tail = []
        tail = [t.strip() for t in tail if t.strip()]
        return msg + (": " + " / ".join(tail) if tail else "")

    # ---- events stream -------------------------------------------------------------

    def follow(self, rid: str, since: int = 0, stop: threading.Event | None = None):
        """Yield NDJSON lines (bytes, with seq) after seq `since`, until the run
        has finished and every event has been sent."""
        run = self.get(rid)
        reader = EventsReader(run.events_file)
        while True:
            finished = run.finished.is_set()
            batch = reader.read_new()
            out = [
                json.dumps({"seq": seq, **ev}).encode() + b"\n"
                for seq, ev in batch
                if seq > since
            ]
            if out:
                yield b"".join(out)
            if finished and not batch:
                return
            if stop is not None and stop.is_set():
                return
            if not batch:
                time.sleep(POLL_S)

    # ---- QC ---------------------------------------------------------------------

    def qc_summary(self, rid: str) -> dict:
        from ..qc import SUMMARY_JSON

        run = self.get(rid)
        f = Path(run.rec["work"]) / "qc" / SUMMARY_JSON
        if not f.is_file():
            raise RunError(404, "no_qc", f"no QC for run {rid} yet")
        return json.loads(f.read_text(encoding="utf-8"))

    def qc_report(self, rid: str) -> Path:
        summary = self.qc_summary(rid)
        report = summary.get("report")
        if not report or not os.path.isfile(report):
            raise RunError(404, "no_report", f"run {rid} has no QC report")
        return Path(report)

    # ---- shutting down ---------------------------------------------------------------

    def shutdown(self, reason: str = "the helper was stopped") -> int:
        """Stop running runs (they become interrupted); queued runs stay queued
        and are queued again on the next start. Returns the number stopped."""
        with self.lock:
            self.closing = True
            running = self.active()
            for run in running:
                run.stop_reason = reason
                self._stop(run)
        deadline = time.monotonic() + self.cancel_grace + 5
        for run in running:
            run.finished.wait(max(0.0, deadline - time.monotonic()))
        return len(running)
