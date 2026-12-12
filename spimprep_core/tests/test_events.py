"""Progress events (spimprep_core.events, `--events FILE`)."""

import datetime
import json
import logging
import os

import pytest

from spimprep_core import cli, events

EVENTS_NAME = "events.ndjson"  # conftest.run_dirs writes it there

STEPS = ["import", "flatfield", "register", "fuse", "qc"]


def check_stream(evs):
    """Shared checks: every event has an ISO time and a type, steps start
    before they end, progress is monotonic within a step and stage and ends
    at done == total, and the stream ends with a state event."""
    started = []
    last = {}
    for e in evs:
        datetime.datetime.fromisoformat(e["t"])
        if e["type"] == "step":
            if e["status"] == "start":
                started.append(e["step"])
            else:
                assert e["step"] in started
                assert e["seconds"] >= 0
        elif e["type"] == "progress":
            key = (e["step"], e.get("stage"))
            assert e["step"] in started
            assert 0 <= e["done"] <= e["total"]
            if key in last and last[key]["unit"] == e["unit"]:
                assert e["done"] >= last[key]["done"]
            last[key] = e
    for key, e in last.items():
        assert e["done"] == e["total"], key
    assert evs[-1]["type"] == "state"
    return last


def test_run_events(run_dirs):
    work, _, _ = run_dirs
    evs = events.read(work.parent / EVENTS_NAME)
    last = check_stream(evs)
    assert evs[-1]["state"] == "done"
    steps = [e for e in evs if e["type"] == "step"]
    for name in STEPS:
        assert [e["status"] for e in steps if e["step"] == name] == ["start", "end"]
    assert [e["step"] for e in steps if e["status"] == "start"] == STEPS
    units = {k: e["unit"] for k, e in last.items()}
    assert units[("import", None)] == "tile slabs"
    assert units[("flatfield", "sample")] == "channels"
    assert units[("flatfield", "fit")] == "channels"
    assert units[("register", "channel scoring")] == "samples"
    assert units[("register", "registration")] == "stage"
    assert units[("register", "tile gains")] == "samples"
    assert units[("fuse", None)] == "blocks"
    assert last[("flatfield", "fit")]["total"] == 2
    (qc,) = [e for e in evs if e["type"] == "qc"]
    summary = json.loads((work / "qc" / "summary.json").read_text())
    assert qc["status"] == summary["status"]
    assert qc["n_flags"] == summary["n_flags"]
    logs = [e for e in evs if e["type"] == "log"]
    assert any(e["message"] == "=== fuse" for e in logs)
    assert {e["level"] for e in logs} <= {"INFO", "WARNING", "ERROR"}


def test_cli_failure_writes_failed_state(tmp_path):
    path = tmp_path / "ev.ndjson"
    with pytest.raises(FileNotFoundError):
        cli.main(["register", str(tmp_path / "missing"), "--events", str(path)])
    evs = events.read(path)
    assert evs[-1]["type"] == "state"
    assert evs[-1]["state"] == "failed"
    assert "FileNotFoundError" in evs[-1]["error"]
    failed = [e for e in evs if e["type"] == "step" and e["status"] == "failed"]
    assert [e["step"] for e in failed] == ["register"]


def test_session_appends_and_throttles(tmp_path, monkeypatch):
    path = tmp_path / "ev.ndjson"
    monkeypatch.setattr(events, "MIN_INTERVAL", 3600)
    for _ in range(2):
        with events.session(path):
            with events.step("fuse"):
                for i in range(101):
                    events.progress(i, 100, "blocks")
    evs = events.read(path)
    prog = [e for e in evs if e["type"] == "progress"]
    # per session: the first, and the final one (done == total) past the throttle
    assert [e["done"] for e in prog] == [0, 100, 0, 100]
    assert [e["state"] for e in evs if e["type"] == "state"] == ["done", "done"]


def test_no_events_outside_a_session_or_in_workers(tmp_path, monkeypatch):
    events.progress(1, 2, "x")  # no session: nothing happens
    events.emit("log", message="x")
    path = tmp_path / "ev.ndjson"
    with events.session(path):
        real = os.getpid()
        monkeypatch.setattr(os, "getpid", lambda: real + 1)  # a forked worker
        events.progress(1, 2, "x", step="fuse")
        logging.getLogger("spimprep").info("from a worker")
        monkeypatch.setattr(os, "getpid", lambda: real)
    assert [e["type"] for e in events.read(path)] == ["state"]


def test_stdout(capsys):
    with events.session("-"):
        events.emit("note", message="hello")
    lines = capsys.readouterr().out.splitlines()
    assert [json.loads(line)["type"] for line in lines] == ["note", "state"]
