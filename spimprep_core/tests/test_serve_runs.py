"""spimprep serve runs (#102): queue, events stream, cancel, restart, QC.

Most tests run tests/fake_spimprep.py in place of `spimprep run` (fast, and
sleeps on request so a run can be cancelled); test_run_synthetic runs the real
pipeline on the synthetic acquisition through the API.
"""

import http.client
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from spimprep_core.serve import procs
from spimprep_core.serve import runs as runs_mod
from test_serve import (  # noqa: F401 - fixtures
    SITE,
    TOKEN,
    as_json,
    files,
    no_user_config,
    request,
    start,
)

FAKE = str(Path(__file__).with_name("fake_spimprep.py"))
FAST_SET = {  # tests/conftest.py small_cfg, as a request's "set"
    "workers": min(4, os.cpu_count() or 1),
    "import.intensity_rescaling": 1.0,
    "flatfield.max_n_images": 200,
    "registration.registration_binning": {"z": 1, "y": 1, "x": 1},
    "fusion.output_chunksize": {"z": 32, "y": 128, "x": 128},
    "flatfield.out_chunks": [32, 128, 128],
    "import.shard_zyx": [32, 128, 128],
    "import.chunk_z": 8,
    "intensity_normalization.z_bin": 32,
    "intensity_normalization.z_step": 2,
    "intensity_normalization.downsample": 1,
    "overlap_scoring.downsample": 1,
    "overlap_scoring.max_shift_px": 8,
}


def fake_manager(state, max_runs=1, grace=5.0, queue_mode="auto", **env):
    e = dict(os.environ)
    e.update({k: str(v) for k, v in env.items()})
    return runs_mod.RunManager(
        state,
        max_runs=max_runs,
        program=[sys.executable, FAKE],
        cancel_grace=grace,
        env=e,
        queue_mode=queue_mode,
    )


@pytest.fixture
def fake_helper(no_user_config):
    """A helper whose runs are fake_spimprep.py; .use(**env) swaps its manager."""
    srv = start()
    state = no_user_config / "state"

    def use(max_runs=1, grace=5.0, queue_mode="auto", **env):
        srv.runs = fake_manager(state, max_runs, grace, queue_mode, **env)
        srv.runs.load()
        return srv.runs

    srv.use = use
    use()
    yield srv
    srv.runs.shutdown()
    srv.stopping.set()
    srv.shutdown()
    srv.server_close()


def post_run(srv, body):
    return request(srv, "POST", "/api/runs", origin=SITE, body=body)


def get(srv, path):
    r, raw = request(srv, "GET", path, origin=SITE)
    assert r.status == 200, raw
    return as_json(raw)


def wait_state(srv, rid, states, timeout=60):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        run = get(srv, f"/api/runs/{rid}")
        if run["state"] in states:
            return run
        time.sleep(0.1)
    raise AssertionError(f"run {rid} still {run['state']} after {timeout} s")


def stream(srv, rid, since=None, timeout=120):
    """The events stream of a run until it ends (list of events)."""
    conn = http.client.HTTPConnection("127.0.0.1", srv.port, timeout=timeout)
    path = f"/api/runs/{rid}/events" + (f"?since={since}" if since is not None else "")
    conn.request(
        "GET",
        path,
        headers={"Authorization": f"Bearer {TOKEN}", "Origin": SITE},
    )
    r = conn.getresponse()
    assert r.status == 200
    assert r.getheader("Content-Type").startswith("application/x-ndjson")
    assert r.getheader("Transfer-Encoding") == "chunked"
    assert r.getheader("Access-Control-Allow-Origin") == SITE
    out = [json.loads(line) for line in r.read().decode().splitlines() if line.strip()]
    conn.close()
    return out


@pytest.fixture
def blaze(synthetic):
    return synthetic[0]


def body(blaze, out, **kw):
    return {"input": str(blaze), "output": str(out), **kw}


# ---- validation -------------------------------------------------------------------


@pytest.mark.parametrize(
    "extra, code, field",
    [
        ({"bogus": 1}, "bad_field", "bogus"),
        ({"formats": ["tiff"]}, "bad_value", "formats"),
        ({"formats": []}, "bad_value", "formats"),
        ({"channels": "a"}, "bad_value", "channels"),
        ({"clean_work": "yes"}, "bad_value", "clean_work"),
        ({"set": {"fusion.nope": 1}}, "unknown_key", "set"),
        ({"set": ["fusion.backend=cupy"]}, "bad_value", "set"),
    ],
)
def test_run_bad_requests(fake_helper, blaze, tmp_path, extra, code, field):
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "o.ome.zarr", **extra))
    assert r.status == 422, raw
    err = as_json(raw)
    assert (err["code"], err["field"]) == (code, field)


def test_run_bad_paths(fake_helper, blaze, files, tmp_path):
    r, raw = post_run(fake_helper, {"input": str(blaze)})
    assert r.status == 422 and as_json(raw)["field"] == "output"
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "o.tif"))
    assert r.status == 422 and as_json(raw)["field"] == "output"
    r, raw = post_run(fake_helper, body(tmp_path / "nope", tmp_path / "o.ome.zarr"))
    assert r.status == 404
    r, raw = post_run(fake_helper, body("relative/dir", tmp_path / "o.ome.zarr"))
    assert r.status == 422
    # an input spimprep can't read: the check's problems come back
    r, raw = post_run(fake_helper, body(files, tmp_path / "o.ome.zarr"))
    err = as_json(raw)
    assert r.status == 422 and err["code"] == "check_failed" and err["problems"]
    # an existing output (with both formats, the .ims that would be written)
    (tmp_path / "x.ims").write_bytes(b"")
    r, raw = post_run(
        fake_helper,
        body(blaze, tmp_path / "x.ome.zarr", formats=["ome_zarr", "imaris"]),
    )
    assert r.status == 422 and as_json(raw)["code"] == "exists"
    assert not fake_helper.runs.runs  # nothing queued


def test_run_command(fake_helper, blaze, tmp_path):
    out = tmp_path / "b.ome.zarr"
    r, raw = post_run(
        fake_helper,
        body(
            blaze,
            out,
            channels=["Abeta", "PI"],
            formats=["imaris", "ome_zarr"],
            clean_work=True,
            set={
                "fusion.backend": "numpy",
                "registration.registration_binning": {"z": 2},
            },
        ),
    )
    assert r.status == 201, raw
    run = as_json(raw)
    cmd = run["command"]
    assert cmd[:3] == ["spimprep", "run", str(blaze)]
    assert cmd[cmd.index("--work") + 1] == str(tmp_path / "b_work")
    assert cmd.count("--format") == 2 and "--clean-work" in cmd
    assert cmd[cmd.index("--channels") + 1 : cmd.index("--channels") + 3] == [
        "Abeta",
        "PI",
    ]
    assert 'fusion.backend="numpy"' in cmd
    assert 'registration.registration_binning={"z": 2}' in cmd
    assert run["outputs"] == {
        "ome_zarr": str(out),
        "imaris": str(tmp_path / "b.ims"),
    }
    # the args parse as a real `spimprep run`
    from spimprep_core import cli

    args = cli.build_parser().parse_args(cmd[1:])
    cfg = cli.resolve_config(args)
    assert cfg["fusion"]["backend"] == "numpy"
    assert cfg["registration"]["registration_binning"] == {"z": 2}
    assert cfg["import"]["channels"] == ["Abeta", "PI"]
    wait_state(fake_helper, run["id"], runs_mod.FINISHED)


# ---- running --------------------------------------------------------------------


def test_run_fake_done(fake_helper, blaze, tmp_path):
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))
    assert r.status == 201
    run = as_json(raw)
    assert run["state"] in ("queued", "running") and run["id"].startswith("r-")
    events = stream(fake_helper, run["id"])
    assert [e["seq"] for e in events] == list(range(1, len(events) + 1))
    states = [e["state"] for e in events if e["type"] == "state"]
    assert states == ["queued", "running", "done"]
    assert {"step", "progress", "qc"} <= {e["type"] for e in events}
    run = get(fake_helper, f"/api/runs/{run['id']}")
    assert run["state"] == "done" and run["exit_code"] == 0 and run["error"] is None
    assert run["fraction"] == 1.0 and run["step"] is None
    assert run["steps"]["import"] == {"seconds": 0.1}
    assert run["qc"] == {"status": "pass", "n_flags": 0, "flags": []}
    assert run["last_seq"] == len(events)
    # resume from a seq
    later = stream(fake_helper, run["id"], since=3)
    assert later == events[3:]
    listed = get(fake_helper, "/api/runs")["runs"]
    assert [x["id"] for x in listed] == [run["id"]]


def test_run_progress_while_running(fake_helper, blaze, tmp_path):
    fake_helper.use(FAKE_SPIMPREP_SLEEP=30)
    run = as_json(post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))[1])
    end = time.monotonic() + 20
    while True:
        v = get(fake_helper, f"/api/runs/{run['id']}")
        if v["step"] == "fuse" or time.monotonic() > end:
            break
        time.sleep(0.1)
    assert v["state"] == "running" and v["step"] == "fuse"
    assert v["step_fraction"] == 0.5
    w = runs_mod.STEP_WEIGHTS
    expect = (w["import"] + 0.5 * w["fuse"]) / sum(w.values())
    assert v["fraction"] == pytest.approx(expect, abs=1e-3)
    assert v["started"] and v["finished"] is None


def test_run_failed(fake_helper, blaze, tmp_path):
    fake_helper.use(FAKE_SPIMPREP_EXIT=2)
    run = as_json(post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))[1])
    v = wait_state(fake_helper, run["id"], runs_mod.FINISHED)
    assert v["state"] == "failed" and v["exit_code"] == 2
    assert v["error"] == "RuntimeError: boom"
    assert v["steps"]["fuse"]["error"] == "boom"
    states = [
        e["state"] for e in stream(fake_helper, run["id"]) if e["type"] == "state"
    ]
    assert states == ["queued", "running", "failed"]  # no second failed event


def test_run_killed_without_state(fake_helper, blaze, tmp_path):
    fake_helper.use(FAKE_SPIMPREP_EXIT=3, FAKE_SPIMPREP_SILENT=1)
    run = as_json(post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))[1])
    v = wait_state(fake_helper, run["id"], runs_mod.FINISHED)
    assert v["state"] == "failed"
    assert v["error"].startswith("spimprep exited with code 3")
    assert "RuntimeError: boom" in v["error"]  # the output's last lines


def test_queue_and_conflicts(fake_helper, blaze, tmp_path):
    fake_helper.use(FAKE_SPIMPREP_SLEEP=30)
    a = as_json(post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))[1])
    b = as_json(post_run(fake_helper, body(blaze, tmp_path / "b.ome.zarr"))[1])
    c = as_json(post_run(fake_helper, body(blaze, tmp_path / "c.ome.zarr"))[1])
    assert a["state"] == "running"
    assert (b["state"], b["position"]) == ("queued", 0)
    assert (c["state"], c["position"]) == ("queued", 1)
    # same output, or same work folder, as an active run
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "b.ome.zarr"))
    assert r.status == 409 and as_json(raw)["code"] == "conflict"
    r, raw = post_run(
        fake_helper, body(blaze, tmp_path / "d.ome.zarr", work=str(tmp_path / "a_work"))
    )
    assert r.status == 409
    # cancel the queued one: removed from the queue
    r, raw = request(fake_helper, "POST", f"/api/runs/{b['id']}/cancel", origin=SITE)
    assert r.status == 202 and as_json(raw)["state"] == "cancelled"
    assert get(fake_helper, f"/api/runs/{c['id']}")["position"] == 0
    # cancelling again: 409
    r, raw = request(fake_helper, "POST", f"/api/runs/{b['id']}/cancel", origin=SITE)
    assert r.status == 409
    r, _ = request(fake_helper, "POST", "/api/runs/r-nope/cancel", origin=SITE)
    assert r.status == 404
    r, _ = request(fake_helper, "GET", f"/api/runs/{a['id']}/cancel", origin=SITE)
    assert r.status == 405


def test_max_runs(fake_helper, blaze, tmp_path):
    fake_helper.use(max_runs=2, FAKE_SPIMPREP_SLEEP=30)
    ids = [
        as_json(post_run(fake_helper, body(blaze, tmp_path / f"{n}.ome.zarr"))[1])["id"]
        for n in "abc"
    ]
    states = [get(fake_helper, f"/api/runs/{i}")["state"] for i in ids]
    assert states == ["running", "running", "queued"]


def test_cancel_running(fake_helper, blaze, tmp_path):
    pidfile = tmp_path / "child.pid"
    fake_helper.use(FAKE_SPIMPREP_SLEEP=60, FAKE_SPIMPREP_PIDFILE=pidfile)
    a = as_json(post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))[1])
    b = as_json(post_run(fake_helper, body(blaze, tmp_path / "b.ome.zarr"))[1])
    end = time.monotonic() + 20
    while not pidfile.exists() and time.monotonic() < end:
        time.sleep(0.05)
    time.sleep(0.2)
    child = int(pidfile.read_text())
    assert procs.start_token(child) is not None
    t0 = time.monotonic()
    r, raw = request(fake_helper, "POST", f"/api/runs/{a['id']}/cancel", origin=SITE)
    assert r.status == 202
    v = wait_state(fake_helper, a["id"], runs_mod.FINISHED, timeout=20)
    assert v["state"] == "cancelled" and v["error"] is None
    assert time.monotonic() - t0 < 10  # SIGTERM / CTRL_BREAK, not the 5 s kill
    states = [e["state"] for e in stream(fake_helper, a["id"]) if e["type"] == "state"]
    assert states == ["queued", "running", "cancelled"]
    # the run's own child process is gone too
    end = time.monotonic() + 10
    while procs.start_token(child) is not None and time.monotonic() < end:
        time.sleep(0.1)
    assert procs.start_token(child) is None
    # the next run starts
    assert wait_state(fake_helper, b["id"], ("running",))["state"] == "running"


@pytest.mark.skipif(os.name == "nt", reason="SIGTERM is not ignorable on Windows")
def test_cancel_kills_after_grace(fake_helper, blaze, tmp_path):
    fake_helper.use(grace=1.0, FAKE_SPIMPREP_SLEEP=60)
    m = fake_helper.runs
    m.program = [
        sys.executable,
        "-c",
        "import signal, time; signal.signal(signal.SIGTERM, signal.SIG_IGN); "
        "time.sleep(60)",
    ]
    a = as_json(post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))[1])
    wait_state(fake_helper, a["id"], ("running",))
    time.sleep(0.5)
    request(fake_helper, "POST", f"/api/runs/{a['id']}/cancel", origin=SITE)
    t0 = time.monotonic()
    v = wait_state(fake_helper, a["id"], runs_mod.FINISHED, timeout=15)
    assert v["state"] == "cancelled"
    assert time.monotonic() - t0 >= 0.8  # SIGTERM ignored: killed after the grace


# ---- QC ------------------------------------------------------------------------


def test_qc_endpoints(fake_helper, blaze, tmp_path):
    out = tmp_path / "a.ome.zarr"
    run = as_json(post_run(fake_helper, body(blaze, out))[1])
    wait_state(fake_helper, run["id"], runs_mod.FINISHED)
    r, raw = request(fake_helper, "GET", f"/api/runs/{run['id']}/qc", origin=SITE)
    assert r.status == 404 and as_json(raw)["code"] == "no_qc"
    # what `spimprep run` would have written
    qc = tmp_path / "a_work" / "qc"
    qc.mkdir(parents=True)
    report = tmp_path / "a_qc.html"
    report.write_text("<html>report</html>", encoding="utf-8")
    (qc / "summary.json").write_text(
        json.dumps({"status": "pass", "n_flags": 0, "report": str(report)})
    )
    assert get(fake_helper, f"/api/runs/{run['id']}/qc")["status"] == "pass"
    r, raw = request(fake_helper, "GET", f"/api/runs/{run['id']}/report", origin=SITE)
    assert r.status == 200 and raw == b"<html>report</html>"
    assert r.getheader("Content-Type").startswith("text/html")
    assert r.getheader("Access-Control-Allow-Origin") == SITE
    r, _ = request(fake_helper, "GET", f"/api/runs/{run['id']}/report", token=None)
    assert r.status == 401


# ---- restart of the helper ----------------------------------------------------------


def dead_pid():
    p = subprocess.Popen([sys.executable, "-c", "pass"])
    p.wait()
    return p.pid


def write_record(state_root, rid, order, state, tmp_path, **extra):
    folder = Path(state_root) / "runs" / rid
    folder.mkdir(parents=True)
    out = tmp_path / f"{rid}.ome.zarr"
    events = folder / runs_mod.EVENTS
    args = ["run", str(tmp_path), str(out), "--work", str(tmp_path / f"{rid}_work")]
    args += ["--events", str(events)]
    rec = {
        "id": rid,
        "order": order,
        "state": state,
        "request": {},
        "input": str(tmp_path),
        "output": str(out),
        "outputs": {"ome_zarr": str(out)},
        "formats": None,
        "channels": None,
        "work": str(tmp_path / f"{rid}_work"),
        "argv": [sys.executable, FAKE, *args],
        "command": ["spimprep", *args],
        "created": f"2026-12-11T10:0{order}:00Z",
        "started": None,
        "finished": None,
        "pid": None,
        "pid_token": None,
        "exit_code": None,
        "error": None,
        "spimprep_version": "0.0.0",
        **extra,
    }
    (folder / runs_mod.RECORD).write_text(json.dumps(rec))
    with open(events, "a") as f:
        f.write(json.dumps({"t": "x", "type": "state", "state": "queued"}) + "\n")
        if state == "running":
            f.write(json.dumps({"t": "x", "type": "state", "state": "running"}) + "\n")
    return folder


def test_restart_requeue_and_interrupted(tmp_path):
    state = tmp_path / "state"
    write_record(state, "r-1", 1, "running", tmp_path, pid=dead_pid(), pid_token="1")
    write_record(state, "r-3", 3, "queued", tmp_path)
    write_record(state, "r-2", 2, "queued", tmp_path)
    write_record(state, "r-0", 0, "done", tmp_path)
    m = fake_manager(state, FAKE_SPIMPREP_SLEEP=30)
    try:
        counts = m.load()
        assert counts == {"queued": 2, "interrupted": 1, "followed": 0}
        r1 = m.view("r-1")
        assert r1["state"] == "interrupted"
        assert r1["error"] == "the helper stopped while this run ran"
        # queued again in their old order (r-2 before r-3), with a note
        assert m.view("r-2")["state"] == "running"
        r3 = m.view("r-3")
        assert (r3["state"], r3["position"]) == ("queued", 0)
        assert "queued again after the helper restarted" in r3["notes"][0]["message"]
        assert m.view("r-0")["state"] == "done"
        # the record on disk agrees
        rec = json.loads((state / "runs" / "r-1" / runs_mod.RECORD).read_text())
        assert rec["state"] == "interrupted"
    finally:
        m.shutdown()


def test_restart_finished_while_away(tmp_path):
    """A run that finished while no helper ran: its events say done."""
    state = tmp_path / "state"
    folder = write_record(state, "r-1", 1, "running", tmp_path, pid=dead_pid())
    with open(folder / runs_mod.EVENTS, "a") as f:
        f.write(json.dumps({"t": "x", "type": "state", "state": "done"}) + "\n")
    m = fake_manager(state)
    m.load()
    assert m.view("r-1")["state"] == "done"


def test_restart_follows_live_run(tmp_path):
    state = tmp_path / "state"
    folder = write_record(state, "r-1", 1, "running", tmp_path)
    rec = json.loads((folder / runs_mod.RECORD).read_text())
    env = dict(os.environ, FAKE_SPIMPREP_SLEEP="2")
    proc = subprocess.Popen(rec["argv"], env=env, **procs.popen_kwargs())
    rec.update(pid=proc.pid, pid_token=procs.start_token(proc.pid))
    (folder / runs_mod.RECORD).write_text(json.dumps(rec))
    m = fake_manager(state)
    assert m.load()["followed"] == 1
    assert m.view("r-1")["state"] == "running"
    proc.wait()
    assert m.runs["r-1"].finished.wait(10)
    v = m.view("r-1")
    assert v["state"] == "done" and v["qc"]["status"] == "pass"


def test_shutdown_interrupts_running_keeps_queued(tmp_path):
    state = tmp_path / "state"
    m = fake_manager(state, FAKE_SPIMPREP_SLEEP=60)
    blaze_dir = tmp_path
    prepared = [
        {
            "input": str(blaze_dir),
            "output": str(tmp_path / f"{n}.ome.zarr"),
            "outputs": {"ome_zarr": str(tmp_path / f"{n}.ome.zarr")},
            "formats": None,
            "channels": None,
            "work": str(tmp_path / f"{n}_work"),
            "clean_work": False,
            "set": {},
        }
        for n in "ab"
    ]
    a = m.submit(prepared[0])
    b = m.submit(prepared[1])
    time.sleep(0.5)
    assert m.shutdown() == 1
    assert m.view(a["id"])["state"] == "interrupted"
    assert m.view(a["id"])["error"] == "the helper was stopped"
    assert m.view(b["id"])["state"] == "queued"
    # the next helper queues b again
    m2 = fake_manager(state)
    assert m2.load()["queued"] == 1
    assert m2.runs[b["id"]].finished.wait(20)
    assert m2.view(b["id"])["state"] == "done"


def test_ask_stop_not_a_terminal(monkeypatch):
    from spimprep_core import serve

    monkeypatch.setattr(sys, "stdin", None)
    assert serve._ask_stop(1) is True


# ---- the real pipeline ------------------------------------------------------------


def test_run_synthetic(no_user_config, blaze, tmp_path):
    """`spimprep run` through the API on the synthetic acquisition."""
    srv = start()
    try:
        srv.runs.load()
        out = tmp_path / "s.ome.zarr"
        r, raw = post_run(
            srv,
            body(blaze, out, channels=["Abeta", "PI"], set=FAST_SET),
        )
        assert r.status == 201, raw
        rid = as_json(raw)["id"]
        assert as_json(raw)["state"] == "queued"  # the queue starts paused
        assert not post_queue(srv, False)["paused"]
        events = stream(srv, rid, timeout=600)
        run = get(srv, f"/api/runs/{rid}")
        log = (srv.runs.dir / rid / runs_mod.OUTPUT_LOG).read_text()
        assert run["state"] == "done", (run, log[-3000:])
        assert set(run["steps"]) >= {"import", "flatfield", "register", "fuse", "qc"}
        assert run["qc"]["status"] in ("pass", "flag")
        assert out.is_dir()
        steps = [(e["step"], e["status"]) for e in events if e["type"] == "step"]
        assert ("import", "start") in steps and ("fuse", "end") in steps
        progress = [e for e in events if e["type"] == "progress"]
        assert progress and all(e["done"] <= e["total"] for e in progress)
        assert [e["state"] for e in events if e["type"] == "state"] == [
            "queued",
            "running",
            "done",
        ]
        qc = get(srv, f"/api/runs/{rid}/qc")
        assert qc["status"] == run["qc"]["status"]
        r, raw = request(srv, "GET", f"/api/runs/{rid}/report", origin=SITE)
        assert r.status == 200 and b"<html" in raw[:200].lower()
        v = get(srv, "/api/version")
        assert "runs" in v["features"]
    finally:
        srv.runs.shutdown()
        srv.stopping.set()
        srv.shutdown()
        srv.server_close()


# ---- the queue (manual mode) and the helper's work defaults ---------------------


def post_queue(srv, paused):
    r, raw = request(srv, "POST", "/api/queue", origin=SITE, body={"paused": paused})
    assert r.status == 200, raw
    return as_json(raw)


def test_queue_manual(fake_helper, blaze, tmp_path):
    mgr = fake_helper.use(queue_mode="manual", FAKE_SPIMPREP_SLEEP=0.5)
    assert get(fake_helper, "/api/queue") == {
        "mode": "manual",
        "paused": True,
        "queued": 0,
        "running": 0,
    }
    ids = []
    for name in ("a", "b"):
        r, raw = post_run(fake_helper, body(blaze, tmp_path / f"{name}.ome.zarr"))
        assert r.status == 201, raw
        ids.append(as_json(raw)["id"])
    time.sleep(0.5)
    listing = get(fake_helper, "/api/runs")
    assert listing["queue"]["paused"] and listing["queue"]["queued"] == 2
    assert [r["state"] for r in listing["runs"]] == ["queued", "queued"]
    assert get(fake_helper, "/api/version")["queue"]["paused"]

    q = post_queue(fake_helper, False)
    assert not q["paused"] and q["running"] == 1 and q["queued"] == 1
    wait_state(fake_helper, ids[1], ("done",))
    assert get(fake_helper, f"/api/runs/{ids[0]}")["state"] == "done"
    # ran out: paused again, so a new run waits
    end = time.monotonic() + 10
    while not get(fake_helper, "/api/queue")["paused"] and time.monotonic() < end:
        time.sleep(0.05)
    assert get(fake_helper, "/api/queue")["paused"]
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "c.ome.zarr"))
    rid = as_json(raw)["id"]
    time.sleep(0.3)
    assert get(fake_helper, f"/api/runs/{rid}")["state"] == "queued"
    assert mgr.queue == [rid]


def test_queue_pause_lets_running_finish(fake_helper, blaze, tmp_path):
    fake_helper.use(queue_mode="manual", FAKE_SPIMPREP_SLEEP=1.0)
    ids = [
        as_json(post_run(fake_helper, body(blaze, tmp_path / f"{n}.ome.zarr"))[1])["id"]
        for n in ("a", "b")
    ]
    post_queue(fake_helper, False)
    wait_state(fake_helper, ids[0], ("running",))
    q = post_queue(fake_helper, True)
    assert q["paused"] and q["running"] == 1
    wait_state(fake_helper, ids[0], ("done",))
    time.sleep(0.3)
    assert get(fake_helper, f"/api/runs/{ids[1]}")["state"] == "queued"


def test_queue_start_empty_stays_paused(fake_helper):
    fake_helper.use(queue_mode="manual")
    assert post_queue(fake_helper, False)["paused"]


def test_queue_auto(fake_helper):
    assert get(fake_helper, "/api/queue")["mode"] == "auto"
    assert not get(fake_helper, "/api/queue")["paused"]


@pytest.mark.parametrize("bad", [{}, {"paused": "no"}, {"paused": True, "x": 1}])
def test_queue_bad_requests(fake_helper, bad):
    r, raw = request(fake_helper, "POST", "/api/queue", origin=SITE, body=bad)
    assert r.status == 422, raw


def test_queue_restart_waits(no_user_config, blaze, tmp_path):
    """Runs queued again after a restart wait for a start in manual mode."""
    state = no_user_config / "state"
    mgr = fake_manager(state, queue_mode="manual")
    mgr.load()
    prepared = runs_mod.prepare(
        body(blaze, tmp_path / "a.ome.zarr"),
        None,
        lambda *a: {"ok": True, "problems": []},
    )
    rid = mgr.submit(prepared)["id"]
    mgr.shutdown()
    again = fake_manager(state, queue_mode="manual")
    assert again.load()["queued"] == 1
    assert again.paused and again.queue == [rid]
    again.set_paused(False)
    again.runs[rid].finished.wait(30)
    assert again.runs[rid].state == "done"
    again.shutdown()


def test_work_root_and_clean_work_defaults(blaze, tmp_path):
    ok = lambda *a: {"ok": True, "problems": []}  # noqa: E731
    out = tmp_path / "net" / "brain.ims"
    p = runs_mod.prepare(
        body(blaze, out),
        None,
        ok,
        {"work_root": str(tmp_path / "fast"), "clean_work": True},
    )
    assert p["work"] == str(tmp_path / "fast" / "brain_work")
    assert p["clean_work"] is True
    assert "--clean-work" in runs_mod.run_args(p, tmp_path / "e.ndjson")
    # the request wins over the defaults
    p = runs_mod.prepare(
        body(blaze, out, work=str(tmp_path / "w"), clean_work=False),
        None,
        ok,
        {"work_root": str(tmp_path / "fast"), "clean_work": True},
    )
    assert p["work"] == str(tmp_path / "w") and p["clean_work"] is False
    # no defaults: next to the output, kept
    p = runs_mod.prepare(body(blaze, out), None, ok)
    assert p["work"] == str(tmp_path / "net" / "brain_work")
    assert p["clean_work"] is False


def test_helper_work_defaults(no_user_config, blaze, tmp_path):
    srv = start({"work_root": str(tmp_path / "fast"), "queue": "manual"})
    try:
        v = get(srv, "/api/version")
        assert v["work_root"] == str(tmp_path / "fast") and v["clean_work"] is True
        assert v["queue"]["mode"] == "manual" and "queue" in v["features"]
        r, raw = post_run(srv, body(blaze, tmp_path / "b.ome.zarr"))
        assert r.status == 201, raw
        run = as_json(raw)
        assert run["work"] == str(tmp_path / "fast" / "b_work")
        assert "--clean-work" in run["command"] and run["state"] == "queued"
    finally:
        srv.runs.shutdown()
        srv.stopping.set()
        srv.shutdown()
        srv.server_close()
