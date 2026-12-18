"""spimprep serve: security checks, files with ranges, roots, folders, check, config."""

import http.client
import json
import os
import socket
import threading
import urllib.parse
from pathlib import Path

import pytest

from spimprep_core import cli
from spimprep_core.serve import config as serve_config
from spimprep_core.serve import helper_link
from spimprep_core.serve import paths as serve_paths
from spimprep_core.serve import server as serve_server
from spimprep_core.serve.sysinfo import parse_nvidia_smi

TOKEN = "test-token-123"
SITE = "https://www.khanlab.ca"


@pytest.fixture
def no_user_config(monkeypatch, tmp_path):
    """No system or user serve.yaml from the machine running the tests."""
    monkeypatch.setattr(
        serve_config, "system_config_files", lambda: [tmp_path / "sys" / "serve.yaml"]
    )
    monkeypatch.setattr(
        serve_config, "user_config_files", lambda: [tmp_path / "user" / "serve.yaml"]
    )
    monkeypatch.setattr(serve_server, "state_dir", lambda: tmp_path / "state")
    monkeypatch.setenv("SPIMPREP_NO_UPDATE_CHECK", "1")
    return tmp_path


def start(cfg_overrides=None):
    cfg, _ = serve_config.load(overrides={"port": 0, **(cfg_overrides or {})})
    srv = serve_server.make_server(cfg, token=TOKEN)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv


@pytest.fixture
def helper(no_user_config):
    srv = start()
    yield srv
    srv.shutdown()
    srv.server_close()


@pytest.fixture
def files(tmp_path):
    d = tmp_path / "data"
    d.mkdir()
    (d / "a.bin").write_bytes(bytes(range(256)) * 4)  # 1024 bytes
    (d / "sub").mkdir()
    (d / "brain1").mkdir()
    (d / "brain1" / "x_Blaze[00 x 01]_C00.ome.tif").write_bytes(b"")
    return d


def request(
    srv,
    method,
    path,
    token=TOKEN,
    origin=None,
    host=None,
    body=None,
    headers=None,
):
    conn = http.client.HTTPConnection("127.0.0.1", srv.port, timeout=10)
    conn.putrequest(method, path, skip_host=True, skip_accept_encoding=True)
    conn.putheader("Host", host or f"127.0.0.1:{srv.port}")
    if token is not None:
        conn.putheader("Authorization", f"Bearer {token}")
    if origin is not None:
        conn.putheader("Origin", origin)
    data = json.dumps(body).encode() if body is not None else None
    if data is not None:
        conn.putheader("Content-Type", "application/json")
        conn.putheader("Content-Length", str(len(data)))
    for k, v in (headers or {}).items():
        conn.putheader(k, v)
    conn.endheaders(data)
    r = conn.getresponse()
    raw = r.read()
    conn.close()
    return r, raw


def as_json(raw):
    return json.loads(raw.decode())


def fs_url(path) -> str:
    return "/api/fs?" + urllib.parse.urlencode({"path": str(path)})


def files_url(path) -> str:
    return serve_paths.path_to_url(str(path))


# ---- security -------------------------------------------------------------------


def test_version(helper):
    r, raw = request(helper, "GET", "/api/version", origin=SITE)
    assert r.status == 200
    v = as_json(raw)
    assert v["api_version"] == 1
    assert {"check", "files"} <= set(v["features"])
    assert v["roots"] is None and v["cpus"] >= 1 and isinstance(v["gpus"], list)
    assert r.getheader("Access-Control-Allow-Origin") == SITE
    assert "Origin" in r.getheader("Vary")


@pytest.mark.parametrize("token", [None, "wrong", TOKEN + "x", ""])
def test_token_required(helper, token):
    r, raw = request(helper, "GET", "/api/version", token=token, origin=SITE)
    assert r.status == 401
    assert as_json(raw)["code"] == "bad_token"
    # readable by the allowed site
    assert r.getheader("Access-Control-Allow-Origin") == SITE


def test_no_origin_allowed_with_token(helper):
    r, _ = request(helper, "GET", "/api/version")  # curl, scripts
    assert r.status == 200
    assert r.getheader("Access-Control-Allow-Origin") is None


def test_refused_origin_simple_get(helper):
    r, raw = request(helper, "GET", "/api/version", origin="https://evil.example")
    assert r.status == 403
    assert as_json(raw)["code"] == "bad_origin"
    assert r.getheader("Access-Control-Allow-Origin") is None


def test_preflight_allowed(helper):
    r, _ = request(
        helper,
        "OPTIONS",
        "/api/version",
        token=None,
        origin=SITE,
        headers={
            "Access-Control-Request-Method": "GET",
            "Access-Control-Request-Headers": "authorization",
            "Access-Control-Request-Private-Network": "true",
            "Access-Control-Request-Local-Network": "true",
        },
    )
    assert r.status == 204
    assert r.getheader("Access-Control-Allow-Origin") == SITE
    assert "Authorization" in r.getheader("Access-Control-Allow-Headers")
    assert "Range" in r.getheader("Access-Control-Allow-Headers")
    assert r.getheader("Access-Control-Allow-Private-Network") == "true"
    assert r.getheader("Access-Control-Allow-Local-Network") == "true"


@pytest.mark.parametrize("origin", ["https://evil.example", "null", None])
def test_preflight_refused(helper, origin):
    r, _ = request(helper, "OPTIONS", "/api/version", token=None, origin=origin)
    assert r.status == 403
    assert r.getheader("Access-Control-Allow-Origin") is None


@pytest.mark.parametrize(
    "host",
    ["evil.example", "evil.example:8765", "127.0.0.2:8765", "[::2]:1", "localhost:x"],
)
def test_refused_host(helper, host):
    r, raw = request(helper, "GET", "/api/version", origin=SITE, host=host)
    assert r.status == 403
    assert as_json(raw)["code"] == "bad_host"
    r, _ = request(
        helper, "OPTIONS", "/api/version", token=None, origin=SITE, host=host
    )
    assert r.status == 403


@pytest.mark.parametrize(
    "host", ["localhost:9", "127.0.0.1", "[::1]:8765", "[::1]", "LOCALHOST"]
)
def test_loopback_hosts(helper, host):
    r, _ = request(helper, "GET", "/api/version", host=host)
    assert r.status == 200


def test_extra_origin(no_user_config):
    srv = start({"allow_origins": ["https://example.org"]})
    try:
        r, _ = request(srv, "GET", "/api/version", origin="https://example.org")
        assert r.status == 200
        assert r.getheader("Access-Control-Allow-Origin") == "https://example.org"
        r, _ = request(srv, "GET", "/api/version", origin=SITE)  # built-in kept
        assert r.status == 200
    finally:
        srv.shutdown()
        srv.server_close()


def test_unknown_endpoint_and_method(helper):
    r, raw = request(helper, "GET", "/api/nope")
    assert r.status == 404 and as_json(raw)["code"] == "not_found"
    r, _ = request(helper, "POST", "/api/version", body={})
    assert r.status == 405
    # unauthenticated requests learn nothing about endpoints
    r, _ = request(helper, "GET", "/api/nope", token=None)
    assert r.status == 401


def test_bound_to_loopback_only(helper):
    assert helper.server_address[0] == "127.0.0.1"


def test_next_free_port(no_user_config):
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        s.listen()
        busy = s.getsockname()[1]
        cfg, _ = serve_config.load(overrides={"port": busy})
        try:
            srv = serve_server.make_server(cfg, token=TOKEN)
        except OSError:
            pytest.skip("no free port after the busy one")
        try:
            assert busy < srv.port <= busy + 10
        finally:
            srv.server_close()


def test_helper_link():
    link = helper_link("https://www.khanlab.ca/mind-spim-qc/stitch.html", 8766, "a-b_c")
    assert link == (
        "https://www.khanlab.ca/mind-spim-qc/stitch.html"
        "#helper=127.0.0.1:8766&token=a-b_c"
    )


# ---- files -----------------------------------------------------------------------


def test_file_whole_and_head(helper, files):
    url = files_url(files / "a.bin")
    r, raw = request(helper, "GET", url, origin=SITE)
    assert r.status == 200 and len(raw) == 1024
    assert r.getheader("Accept-Ranges") == "bytes"
    assert "Content-Range" in r.getheader("Access-Control-Expose-Headers")
    r, raw = request(helper, "HEAD", url)
    assert r.status == 200 and raw == b"" and r.getheader("Content-Length") == "1024"


@pytest.mark.parametrize(
    "rng,start,end",
    [
        ("bytes=0-9", 0, 9),
        ("bytes=1000-", 1000, 1023),
        ("bytes=-24", 1000, 1023),
        ("bytes=1020-5000", 1020, 1023),
        ("bytes=300-300", 300, 300),
    ],
)
def test_file_ranges(helper, files, rng, start, end):
    r, raw = request(helper, "GET", files_url(files / "a.bin"), headers={"Range": rng})
    assert r.status == 206
    assert r.getheader("Content-Range") == f"bytes {start}-{end}/1024"
    expected = (bytes(range(256)) * 4)[start : end + 1]
    assert raw == expected


@pytest.mark.parametrize(
    "rng", ["bytes=1024-", "bytes=2000-3000", "bytes=-0", "bytes=10-5"]
)
def test_file_range_unsatisfiable(helper, files, rng):
    r, _ = request(helper, "GET", files_url(files / "a.bin"), headers={"Range": rng})
    assert r.status == 416
    assert r.getheader("Content-Range") == "bytes */1024"


def test_file_multi_range_serves_all(helper, files):
    r, raw = request(
        helper, "GET", files_url(files / "a.bin"), headers={"Range": "bytes=0-1,5-6"}
    )
    assert r.status == 200 and len(raw) == 1024


def test_file_keepalive_many_reads(helper, files):
    conn = http.client.HTTPConnection("127.0.0.1", helper.port, timeout=10)
    try:
        for i in range(5):
            conn.request(
                "GET",
                files_url(files / "a.bin"),
                headers={
                    "Authorization": f"Bearer {TOKEN}",
                    "Range": f"bytes={i * 100}-{i * 100 + 9}",
                },
            )
            r = conn.getresponse()
            assert r.status == 206 and len(r.read()) == 10
    finally:
        conn.close()


def test_file_missing_and_folder(helper, files):
    r, raw = request(helper, "GET", files_url(files / "nope.bin"))
    assert r.status == 404
    r, _ = request(helper, "GET", files_url(files / "sub"))
    assert r.status == 404


def test_file_name_with_brackets_and_spaces(helper, files):
    p = files / "13-39 brain_Blaze[00 x 01]_C00.ome.tif"
    p.write_bytes(b"0123456789")
    r, raw = request(helper, "GET", files_url(p), headers={"Range": "bytes=2-4"})
    assert r.status == 206 and raw == b"234"


# ---- roots -----------------------------------------------------------------------


@pytest.fixture
def rooted(no_user_config, files):
    srv = start({"roots": [str(files / "sub")]})
    yield srv, files
    srv.shutdown()
    srv.server_close()


def test_roots_restrict(rooted):
    srv, files = rooted
    (files / "sub" / "in.txt").write_text("inside")
    r, raw = request(srv, "GET", files_url(files / "sub" / "in.txt"))
    assert r.status == 200 and raw == b"inside"
    r, raw = request(srv, "GET", files_url(files / "a.bin"))
    assert r.status == 403 and as_json(raw)["code"] == "outside_roots"
    r, raw = request(srv, "GET", files_url(files / "sub" / ".." / "a.bin"))
    assert r.status == 403
    r, _ = request(srv, "GET", fs_url(files))
    assert r.status == 403
    r, raw = request(srv, "GET", fs_url(files / "sub"))
    assert r.status == 200
    assert as_json(raw)["parent"] is None  # don't offer to go above a root
    r, raw = request(srv, "GET", "/api/fs/roots")
    assert [x["path"] for x in as_json(raw)["roots"]] == [
        os.path.realpath(files / "sub")
    ]
    r, raw = request(srv, "GET", "/api/version")
    assert as_json(raw)["roots"] == [os.path.realpath(files / "sub")]
    r, raw = request(srv, "POST", "/api/check", body={"input": str(files / "brain1")})
    assert r.status == 403 and as_json(raw)["field"] == "input"


@pytest.mark.skipif(os.name == "nt", reason="symlinks need privileges on Windows")
def test_roots_symlink_escape(rooted):
    srv, files = rooted
    os.symlink(files / "a.bin", files / "sub" / "link.bin")
    r, _ = request(srv, "GET", files_url(files / "sub" / "link.bin"))
    assert r.status == 403


# ---- folders -----------------------------------------------------------------------


def test_fs_listing(helper, files):
    r, raw = request(helper, "GET", fs_url(files))
    assert r.status == 200
    d = as_json(raw)
    assert d["path"] == os.path.realpath(files)
    assert d["parent"] == str(Path(os.path.realpath(files)).parent)
    assert d["free_bytes"] > 0
    names = [e["name"] for e in d["entries"]]
    assert names == ["brain1", "sub", "a.bin"]  # folders first
    e = {e["name"]: e for e in d["entries"]}
    assert e["brain1"]["blaze"] is True and e["sub"]["blaze"] is False
    assert e["a.bin"]["kind"] == "file" and e["a.bin"]["size"] == 1024
    assert e["a.bin"]["mtime"].endswith("Z")
    r, raw = request(helper, "GET", fs_url(files / "brain1"))
    assert as_json(raw)["blaze"] is True


def test_fs_errors(helper, files):
    r, raw = request(helper, "GET", "/api/fs")
    assert r.status == 422 and as_json(raw)["field"] == "path"
    r, raw = request(helper, "GET", fs_url("relative/dir"))
    assert r.status == 422
    r, _ = request(helper, "GET", fs_url(files / "missing"))
    assert r.status == 404
    r, _ = request(helper, "GET", fs_url(files / "a.bin"))
    assert r.status == 422


def test_fs_roots_and_recent(helper, files):
    r, raw = request(helper, "GET", "/api/fs/roots")
    d = as_json(raw)
    assert str(Path.home()) in [x["path"] for x in d["roots"]]
    assert d["recent"] == []
    request(helper, "POST", "/api/check", body={"input": str(files / "brain1")})
    r, raw = request(helper, "GET", "/api/fs/roots")
    assert as_json(raw)["recent"] == [os.path.realpath(files / "brain1")]


# ---- check -----------------------------------------------------------------------


def test_check_synthetic(helper, synthetic, tmp_path):
    src, _ = synthetic
    r, raw = request(
        helper,
        "POST",
        "/api/check",
        body={"input": str(src), "output": str(tmp_path / "out" / "s.ome.zarr")},
    )
    assert r.status == 200
    d = as_json(raw)
    assert d["ok"] is True, d["problems"]
    a = d["acquisition"]
    assert a["tiles"] == [2, 3] and a["n_tiles"] == 6
    assert a["channels"] == ["C00", "C01"]
    assert a["bytes"] > 0
    assert d["disk"]["formats"] == ["ome_zarr"]
    assert 0 < d["disk"]["output_bytes"] and 0 <= d["disk"]["work_bytes"]


def test_check_work_estimate(synthetic):
    """The work folder needs raw.zarr (import.mode copy) unless the source is
    read in place (direct: import.mode auto on local storage)."""
    from spimprep_core.io.blaze import read_blaze_layout
    from spimprep_core.serve.check import estimate

    layout = read_blaze_layout(synthetic[0])
    assert estimate(layout, ["ome_zarr"])["work_bytes"] > 0
    assert estimate(layout, ["ome_zarr"], direct=True)["work_bytes"] == 0
    assert estimate(layout, ["ome_zarr"], True, direct=True)["work_bytes"] > 0


def test_check_channels_and_formats(helper, synthetic):
    src, _ = synthetic
    body = {"input": str(src), "channels": ["Abeta", "PI"], "formats": ["imaris"]}
    d = as_json(request(helper, "POST", "/api/check", body=body)[1])
    assert d["ok"] and d["acquisition"]["channels"] == ["Abeta", "PI"]
    assert d["disk"]["formats"] == ["imaris"]
    body["channels"] = ["only-one"]
    d = as_json(request(helper, "POST", "/api/check", body=body)[1])
    assert d["ok"] is False and "channel names" in d["problems"][0]["text"]


def test_check_output_exists(helper, synthetic, tmp_path):
    src, _ = synthetic
    out = tmp_path / "exists.ome.zarr"
    out.mkdir()
    d = as_json(
        request(
            helper, "POST", "/api/check", body={"input": str(src), "output": str(out)}
        )[1]
    )
    assert d["ok"] is False and "exists" in d["problems"][0]["text"]


def test_check_not_blaze(helper, files):
    r, raw = request(helper, "POST", "/api/check", body={"input": str(files / "sub")})
    assert r.status == 200
    d = as_json(raw)
    assert d["ok"] is False and d["problems"][0]["level"] == "error"
    assert d["acquisition"] is None


def test_check_bad_requests(helper, files):
    r, raw = request(helper, "POST", "/api/check", body={})
    assert r.status == 422 and as_json(raw)["field"] == "input"
    r, _ = request(helper, "POST", "/api/check", body={"input": str(files / "nope")})
    assert r.status == 404
    r, raw = request(
        helper, "POST", "/api/check", body={"input": str(files), "formats": ["tiff"]}
    )
    assert r.status == 422 and as_json(raw)["field"] == "formats"
    r, raw = request(helper, "POST", "/api/check", body=[1, 2])
    assert r.status == 422


def test_check_unauthenticated_body_closes(helper, files):
    """A refused POST with an unread body must not poison the kept-alive connection."""
    r, _ = request(
        helper, "POST", "/api/check", token="bad", body={"input": str(files)}
    )
    assert r.status == 401
    assert r.getheader("Connection") == "close"


# ---- paths -------------------------------------------------------------------------


@pytest.mark.parametrize(
    "rest,path",
    [
        ("D%3A/data/brain1/x.tif", "D:\\data\\brain1\\x.tif"),
        ("D:/data/x%20y.tif", "D:\\data\\x y.tif"),
        ("C%3A%5CUsers%5Cme", "C:\\Users\\me"),
        ("//server/share/a.tif", "\\\\server\\share\\a.tif"),
    ],
)
def test_url_to_path_windows(rest, path):
    assert serve_paths.url_to_path(rest, windows=True) == path


@pytest.mark.parametrize("rest", ["data/x.tif", "relative", "%2Fetc"])
def test_url_to_path_windows_rejects_non_drive(rest):
    with pytest.raises(serve_paths.PathError):
        serve_paths.url_to_path(rest, windows=True)


def test_url_to_path_posix():
    assert serve_paths.url_to_path("data/x%20y.tif", windows=False) == "/data/x y.tif"
    assert (
        serve_paths.path_to_url("/data/x y.tif", windows=False)
        == "/files/data/x%20y.tif"
    )
    assert (
        serve_paths.path_to_url("D:\\a b\\c.tif", windows=True)
        == "/files/D%3A/a%20b/c.tif"
    )


@pytest.mark.skipif(os.name != "nt", reason="Windows drive paths")
def test_windows_drive_file(helper, files):
    p = str(files / "a.bin")
    assert p[1] == ":"
    url = "/files/" + p.replace("\\", "/").replace(":", "%3A", 1)
    r, raw = request(helper, "GET", url, headers={"Range": "bytes=0-3"})
    assert r.status == 206 and raw == bytes(range(4))
    r, raw = request(helper, "GET", fs_url(p.rsplit("\\", 1)[0]))
    assert r.status == 200
    assert "a.bin" in [e["name"] for e in as_json(raw)["entries"]]


def test_parse_nvidia_smi():
    out = parse_nvidia_smi("NVIDIA L40S, 46068\nNVIDIA RTX A5000, 24564\n")
    assert out == [
        {"name": "NVIDIA L40S", "memory_bytes": 46068 * 1024 * 1024},
        {"name": "NVIDIA RTX A5000", "memory_bytes": 24564 * 1024 * 1024},
    ]


# ---- config -----------------------------------------------------------------------


def test_config_precedence(no_user_config, tmp_path):
    sys_file = tmp_path / "sys" / "serve.yaml"
    user_file = tmp_path / "user" / "serve.yaml"
    sys_file.parent.mkdir()
    user_file.parent.mkdir()
    sys_file.write_text(
        "port: 9000\nmax_runs: 2\nallow_origins: [https://lab.example]\n"
        "roots: [/sys-root]\n"
    )
    user_file.write_text("port: 9100\nallow_origins: https://me.example\n")
    extra = tmp_path / "extra.yaml"
    extra.write_text("max_runs: 3\nopen_browser: true\n")

    cfg, sources = serve_config.load()
    assert cfg["port"] == 9100 and cfg["max_runs"] == 2
    assert sources == [str(sys_file), str(user_file)]
    assert cfg["roots"] == [os.path.realpath("/sys-root")]
    for o in serve_config.DEFAULT_ORIGINS + [
        "https://lab.example",
        "https://me.example",
    ]:
        assert o in cfg["allow_origins"]

    cfg, sources = serve_config.load(extra, {"port": 9200, "roots": ["/flag-root"]})
    assert cfg["port"] == 9200 and cfg["max_runs"] == 3 and cfg["open_browser"]
    assert cfg["roots"] == [os.path.realpath("/flag-root")]
    assert sources[-2:] == [str(extra), "flags"]


def test_config_defaults(no_user_config):
    cfg, sources = serve_config.load()
    assert sources == []
    assert cfg["port"] == 8765 and cfg["roots"] is None and cfg["max_runs"] == 1
    assert cfg["allow_origins"] == serve_config.DEFAULT_ORIGINS


@pytest.mark.parametrize(
    "text",
    [
        "prot: 1\n",
        "port: lots\n",
        "allow_origins: ['*']\n",
        "allow_origins: [https://a.example/]\n",
        "max_runs: 0\n",
        "roots: 3\n",
        "site_url: file:///x\n",
        "- a list\n",
        "work_root: 3\n",
        "clean_work: maybe\n",
        "queue: later\n",
    ],
)
def test_config_invalid(no_user_config, tmp_path, text):
    f = tmp_path / "bad.yaml"
    f.write_text(text)
    with pytest.raises(ValueError):
        serve_config.load(f)


def test_config_work_and_queue(no_user_config, tmp_path):
    cfg, _ = serve_config.load()
    assert cfg["work_root"] is None and cfg["clean_work"] is True
    assert cfg["queue"] == "manual"
    f = tmp_path / "s.yaml"
    f.write_text("work_root: ~/fast\nclean_work: false\nqueue: auto\n")
    cfg, _ = serve_config.load(f)
    assert cfg["work_root"] == os.path.abspath(os.path.expanduser("~/fast"))
    assert cfg["clean_work"] is False and cfg["queue"] == "auto"


def test_cli_work_and_queue_flags(no_user_config, tmp_path, capsys):
    rc = cli.main(
        [
            "serve",
            "--work-root",
            str(tmp_path),
            "--keep-work",
            "--queue",
            "auto",
            "--print-config",
        ]
    )
    out = capsys.readouterr().out
    assert rc == 0
    assert f"work_root: {tmp_path}" in out
    assert "clean_work: false" in out and "queue: auto" in out


def test_config_missing_file(no_user_config, tmp_path):
    with pytest.raises(FileNotFoundError):
        serve_config.load(tmp_path / "nope.yaml")


def test_cli_print_config(no_user_config, tmp_path, capsys):
    f = tmp_path / "c.yaml"
    f.write_text("max_runs: 4\n")
    rc = cli.main(
        [
            "serve",
            "--print-config",
            "--config",
            str(f),
            "--port",
            "9300",
            "--allow-origin",
            "https://x.example",
        ]
    )
    assert rc == 0
    out = capsys.readouterr().out
    assert f"from: {f}, flags" in out
    assert "port: 9300" in out and "max_runs: 4" in out and "https://x.example" in out


def test_cli_bad_config(no_user_config, tmp_path, capsys):
    f = tmp_path / "c.yaml"
    f.write_text("bogus: 1\n")
    assert cli.main(["serve", "--config", str(f)]) == 2
    assert "unknown setting" in capsys.readouterr().err
