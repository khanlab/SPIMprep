"""spimprep serve: GET/POST /api/update (#103), with the update command faked."""

import sys
import time

import pytest
from test_serve import SITE, as_json, no_user_config, request  # noqa: F401
from test_serve_runs import blaze, body, fake_helper, post_run, wait_state  # noqa: F401

from spimprep_core import update
from spimprep_core.serve import selfupdate


def fake_status(cmd=None, latest="9.9.9", installed="0.1.0", **kw):
    st = {
        "installed": installed,
        "latest": latest,
        "update_available": latest is not None and latest != installed,
        "install": "uv-tool",
        "pinned": False,
        "gpu": False,
        "command": cmd,
        "command_line": " ".join(cmd) if cmd else None,
        "instructions": None,
        "replace_after_exit": False,
    }
    st.update(kw)
    return st


@pytest.fixture
def status(monkeypatch):
    """Set what update.status() returns: status.set(...)."""

    class S:
        value = fake_status()

        def set(self, **kw):
            self.value = fake_status(**kw)

    s = S()
    monkeypatch.setattr(update, "status", lambda timeout=5.0: dict(s.value))
    monkeypatch.setattr(selfupdate, "EXIT_DELAY_S", 0.1)
    return s


def post_update(srv):
    return request(srv, "POST", "/api/update", origin=SITE, body={})


def get_update(srv):
    r, raw = request(srv, "GET", "/api/update", origin=SITE)
    assert r.status == 200, raw
    return as_json(raw)


def wait_job(srv, states, timeout=30):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        v = get_update(srv)
        if v.get("job", {}).get("state") in states:
            return v
        time.sleep(0.05)
    raise AssertionError(f"update job still {v.get('job')}")


def test_get_update(fake_helper, status):
    cmd = ["uv", "tool", "upgrade", "spimprep-core"]
    status.set(cmd=cmd)
    v = get_update(fake_helper)
    assert v["installed"] == "0.1.0" and v["latest"] == "9.9.9"
    assert v["update_available"] and v["command"] == cmd
    assert "job" not in v


@pytest.mark.parametrize(
    "kw, code, http",
    [
        ({"latest": None}, "offline", 503),
        ({"latest": "0.1.0"}, "up_to_date", 409),
        ({"cmd": None, "instructions": "use the new image"}, "cannot_update", 422),
    ],
)
def test_post_update_refused(fake_helper, status, kw, code, http):
    status.set(**kw)
    r, raw = post_update(fake_helper)
    assert r.status == http
    assert as_json(raw)["code"] == code
    assert r.getheader("Access-Control-Allow-Origin") == SITE
    # refused: runs are accepted again, the helper keeps running
    assert not fake_helper.updating and not fake_helper.quit.is_set()


def test_post_update_no_uv(fake_helper, status, monkeypatch):
    status.set(cmd=["uv", "tool", "upgrade", "spimprep-core"])
    monkeypatch.setattr(update.shutil, "which", lambda name: None)
    r, raw = post_update(fake_helper)
    assert r.status == 422 and as_json(raw)["code"] == "no_uv"
    assert not fake_helper.updating


def test_post_update_while_runs_active(fake_helper, status, blaze, tmp_path):
    status.set(cmd=[sys.executable, "-c", "print('updated')"])
    fake_helper.use(FAKE_SPIMPREP_SLEEP=1)
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "out.ome.zarr"))
    assert r.status == 201, raw
    rid = as_json(raw)["id"]
    r, raw = post_update(fake_helper)
    assert r.status == 409
    assert as_json(raw) | {"error": ""} == {
        "error": "",
        "code": "runs_active",
        "active_runs": 1,
    }
    assert not fake_helper.updating
    wait_state(fake_helper, rid, {"done"})
    r, raw = post_update(fake_helper)
    assert r.status == 202, raw


def test_post_update_runs_and_exits(fake_helper, status, blaze, tmp_path):
    cmd = [
        sys.executable,
        "-c",
        "import time; print('resolving'); time.sleep(0.5); print('installed 9.9.9')",
    ]
    status.set(cmd=cmd)
    r, raw = post_update(fake_helper)
    assert r.status == 202, raw
    out = as_json(raw)
    assert out["state"] == "running" and out["version"] == "9.9.9"
    # a second update and new runs are refused while it runs
    r, raw = post_update(fake_helper)
    assert r.status == 409 and as_json(raw)["code"] == "updating"
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "out.ome.zarr"))
    assert r.status == 409 and as_json(raw)["code"] == "updating"
    v = wait_job(fake_helper, {"done"})
    assert v["job"]["exit_code"] == 0
    assert "installed 9.9.9" in v["job"]["log"]
    assert fake_helper.quit.wait(5)
    assert "updated to 9.9.9" in fake_helper.selfupdate.exit_message


def test_post_update_failure_keeps_running(fake_helper, status, blaze, tmp_path):
    status.set(
        cmd=[sys.executable, "-c", "import sys; print('no network'); sys.exit(2)"]
    )
    r, raw = post_update(fake_helper)
    assert r.status == 202, raw
    v = wait_job(fake_helper, {"failed"})
    assert v["job"]["exit_code"] == 2
    assert "no network" in v["job"]["log"]
    assert "code 2" in v["job"]["error"]
    # still a fresh check next to the failed job; runs accepted again
    assert v["latest"] == "9.9.9"
    time.sleep(0.3)
    assert not fake_helper.quit.is_set() and not fake_helper.updating
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "out.ome.zarr"))
    assert r.status == 201, raw


def test_post_update_windows_hands_off(fake_helper, status, monkeypatch):
    status.set(cmd=["uv", "tool", "upgrade", "spimprep-core"], replace_after_exit=True)
    monkeypatch.setattr(update.shutil, "which", lambda name: "/bin/uv")
    started = []
    monkeypatch.setattr(update, "run_after_exit", lambda cmd: started.append(cmd))
    r, raw = post_update(fake_helper)
    assert r.status == 202, raw
    assert as_json(raw)["state"] == "handed_off"
    assert started == [["/bin/uv", "tool", "upgrade", "spimprep-core"]]
    assert fake_helper.quit.wait(5)
    assert "new window" in fake_helper.selfupdate.exit_message


def test_update_status_real(monkeypatch):
    """update.status() without PyPI: newer version, a uv tool install."""
    monkeypatch.setattr(update, "latest_version", lambda timeout=5.0: "99.0")
    monkeypatch.setattr(update, "_write_cache", lambda latest: None)
    monkeypatch.setattr(
        update, "detect_install", lambda prefix=None: update.Install("uv-tool")
    )
    st = update.status()
    assert st["update_available"] and st["latest"] == "99.0"
    assert st["command"] == ["uv", "tool", "upgrade", "spimprep-core"]
    assert st["command_line"] == "uv tool upgrade spimprep-core"
    monkeypatch.setattr(update, "latest_version", lambda timeout=5.0: None)
    st = update.status()
    assert st["latest"] is None and not st["update_available"] and st["command"] is None


def test_unread_body_keeps_connection_usable(fake_helper, blaze, tmp_path):
    """A body an endpoint doesn't read (`{}` to cancel) must not prefix the next
    request on the same keep-alive connection (seen as a failed CORS preflight)."""
    import http.client

    fake_helper.use(FAKE_SPIMPREP_SLEEP=30)
    r, raw = post_run(fake_helper, body(blaze, tmp_path / "a.ome.zarr"))
    rid = as_json(raw)["id"]
    conn = http.client.HTTPConnection("127.0.0.1", fake_helper.port, timeout=10)
    auth = {"Authorization": "Bearer test-token-123", "Origin": SITE}
    conn.request(
        "POST",
        f"/api/runs/{rid}/cancel",
        body=b"{}",
        headers={**auth, "Content-Type": "application/json"},
    )
    r = conn.getresponse()
    r.read()
    assert r.status == 202
    conn.request(
        "OPTIONS",
        "/api/runs",
        headers={
            "Origin": SITE,
            "Access-Control-Request-Method": "POST",
            "Access-Control-Request-Headers": "authorization, content-type",
        },
    )
    r = conn.getresponse()
    r.read()
    assert r.status == 204
    assert r.getheader("Access-Control-Allow-Origin") == SITE
    conn.request("GET", "/api/version", headers=auth)
    r = conn.getresponse()
    r.read()
    assert r.status == 200
    conn.close()
    wait_state(fake_helper, rid, {"cancelled"})
