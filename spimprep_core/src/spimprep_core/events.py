"""Structured progress events (``spimprep <step> --events FILE``).

NDJSON: one JSON object per line, written and flushed as things happen, so
another process (scripts, the local helper, drop-folder automation) can tail
the file. The file is opened for appending: several commands (``spimprep
import``, then ``register``, ...) can share one file. ``-`` writes to stdout.

Every event has ``t`` (ISO time with UTC offset) and ``type``:

- ``{"type": "step", "step": "import", "status": "start"}``, then
  ``"status": "end", "seconds": ...`` (``"status": "failed"`` with ``error``
  when the step raised). Steps: import, flatfield, register, fuse, imaris,
  qc, convert.
- ``{"type": "progress", "step": "import", "done": 12, "total": 188,
  "unit": "tile slabs"}``. When a step has several parts, ``stage`` names the
  part, and done/total count within it (they restart at the next stage).
  Throttled to one event per MIN_INTERVAL seconds per step and stage; the
  first and the last (done == total) are always written.
- ``{"type": "log", "level": "INFO", "message": ...}``: the "spimprep"
  logger's records, at the level the command logs at (-v / -q).
- ``{"type": "qc", "status": "pass", "n_flags": 0, "flags": []}``.
- ``{"type": "state", "state": "done"}`` or ``{"type": "state", "state":
  "failed", "error": ...}``: the last event of a command.

Only the process that opened the file writes (pool workers, forked or
spawned, never do); progress is counted in the parent as pool tasks finish.
Without an open file every function here does nothing.
"""

from __future__ import annotations

import contextlib
import datetime
import json
import logging
import os
import sys
import threading
import time
from pathlib import Path

MIN_INTERVAL = 0.5  # seconds between progress events of one step and stage

_lock = threading.RLock()
_sink = None  # dict(file, pid, close, last) while events are being written
_steps: list[str] = []


def now() -> str:
    return datetime.datetime.now().astimezone().isoformat(timespec="milliseconds")


def enabled() -> bool:
    return _sink is not None and _sink["pid"] == os.getpid()


def emit(type: str, **fields) -> None:
    """Write one event (no-op without an events file or in a worker)."""
    if not enabled():
        return
    line = json.dumps({"t": now(), "type": type, **fields}, default=str)
    with _lock:
        f = _sink["file"]
        f.write(line + "\n")
        f.flush()


def current_step() -> str | None:
    return _steps[-1] if _steps else None


def progress(
    done: int,
    total: int,
    unit: str,
    stage: str | None = None,
    step: str | None = None,
) -> None:
    """Progress of the current step (throttled, see MIN_INTERVAL)."""
    if not enabled():
        return
    step = step or current_step()
    key = (step, stage)
    t = time.monotonic()
    last = _sink["last"]
    final = done >= total
    if not final and key in last and t - last[key] < MIN_INTERVAL:
        return
    last[key] = t
    fields = {"step": step}
    if stage is not None:
        fields["stage"] = stage
    emit("progress", **fields, done=int(done), total=int(total), unit=unit)


@contextlib.contextmanager
def step(name: str):
    """step start/end events around a block; nested steps are allowed."""
    t0 = time.time()
    emit("step", step=name, status="start")
    _steps.append(name)
    try:
        yield
    except BaseException as e:
        emit(
            "step",
            step=name,
            status="failed",
            seconds=round(time.time() - t0, 1),
            error=error_text(e),
        )
        raise
    else:
        emit("step", step=name, status="end", seconds=round(time.time() - t0, 1))
    finally:
        _steps.pop()


def error_text(e: BaseException) -> str:
    if isinstance(e, KeyboardInterrupt):
        return "interrupted"
    msg = str(e)
    return f"{type(e).__name__}: {msg}" if msg else type(e).__name__


class EventLogHandler(logging.Handler):
    """Log records as ``log`` events."""

    def emit(self, record: logging.LogRecord) -> None:
        if not enabled():
            return
        try:
            emit("log", level=record.levelname, message=record.getMessage())
        except Exception:  # noqa: BLE001 - logging must not raise
            self.handleError(record)


@contextlib.contextmanager
def session(path, logger: str = "spimprep"):
    """Write events to path (appending; "-": stdout) for the duration of the
    block, ending with a ``state`` event (done, or failed and re-raise).
    path None: no events."""
    global _sink
    if path is None:
        yield
        return
    if _sink is not None:
        raise RuntimeError("an events session is already open")
    if str(path) == "-":
        f, close = sys.stdout, False
    else:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        f, close = open(p, "a", encoding="utf-8"), True
    _sink = {"file": f, "pid": os.getpid(), "last": {}}
    handler = EventLogHandler()
    log = logging.getLogger(logger)
    log.addHandler(handler)
    try:
        yield
    except BaseException as e:
        emit("state", state="failed", error=error_text(e))
        raise
    else:
        emit("state", state="done")
    finally:
        log.removeHandler(handler)
        with _lock:
            _sink = None
            _steps.clear()
        if close:
            f.close()


def read(path) -> list[dict]:
    """The events in an NDJSON file (for tests and scripts)."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    return [json.loads(line) for line in lines if line.strip()]
