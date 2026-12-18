"""The ``spimprep serve`` HTTP server (standard library ``ThreadingHTTPServer``).

Every request is checked (docs/helper-api.md, "Security"):

1. bound to 127.0.0.1 only;
2. the Host header must be loopback (blocks DNS rebinding);
3. ``Origin``, when present, must be on the allowlist, on preflights *and* on
   the requests themselves (simple GETs are not preflighted);
4. ``Authorization: Bearer <token>`` on every request, compared in constant time;
5. CORS echoes the allowed origin (never ``*``), and preflights answer the
   Private Network Access / Local Network Access request headers.
"""

from __future__ import annotations

import json
import logging
import mimetypes
import os
import re
import secrets
import socket
import socketserver
import threading
import time
import urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

from .. import __version__
from . import check as check_mod
from . import paths as paths_mod
from . import runs as runs_mod
from . import selfupdate
from . import sysinfo
from .config import PORT_TRIES, state_dir

log = logging.getLogger("spimprep.serve")

API_VERSION = 1
MAX_BODY = 1 << 20
LOOPBACK_HOSTS = {"127.0.0.1", "localhost", "::1"}
CHUNK = 1 << 20
_RANGE_RE = re.compile(r"^bytes=(\d*)-(\d*)$")
_RUN_RE = re.compile(r"^/api/runs/([A-Za-z0-9-]+)(?:/(cancel|events|qc|report))?$")


class HttpError(Exception):
    def __init__(self, status: int, code: str, message: str, field: str | None = None):
        super().__init__(message)
        self.status, self.code, self.field = status, code, field


def host_is_loopback(host_header: str | None) -> bool:
    """``127.0.0.1[:port]``, ``localhost[:port]`` or ``[::1][:port]``."""
    h = (host_header or "").strip().lower()
    if not h:
        return False
    if h.startswith("["):
        name, sep, rest = h[1:].partition("]")
        if not sep or (rest and not re.fullmatch(r":\d{1,5}", rest)):
            return False
    else:
        name, _, port = h.partition(":")
        if port and not port.isdigit():
            return False
    return name in LOOPBACK_HOSTS


class HelperServer(ThreadingHTTPServer):
    daemon_threads = True
    # Windows: SO_REUSEADDR would let us bind a port another helper listens on
    allow_reuse_address = os.name != "nt"

    def __init__(self, port: int, cfg: dict, token: str | None = None):
        self.cfg = cfg
        self.token = token or secrets.token_urlsafe(24)
        self.origins = set(cfg["allow_origins"])
        self.roots = cfg.get("roots") or None
        self.recent = paths_mod.Recent(state_dir() / "recent.json")
        self._gpus = None
        self._gpus_lock = threading.Lock()
        self._update_thread = None
        super().__init__(("127.0.0.1", port), Handler)
        self.runs = runs_mod.RunManager(
            state_dir(), cfg.get("max_runs", 1), queue_mode=cfg.get("queue", "auto")
        )
        self.stopping = threading.Event()  # ends events streams on shutdown
        self.quit = threading.Event()  # set: serve_until_stopped returns
        self.updating = False
        self.submit_lock = threading.Lock()
        self.selfupdate = selfupdate.SelfUpdate(state_dir(), self.quit)

    def claim_update(self, flag: bool) -> int:
        """Mark the helper as updating (or not); returns the active runs."""
        with self.submit_lock:
            self.updating = flag
            return len(self.runs.active())

    def server_bind(self):
        if os.name == "nt" and hasattr(socket, "SO_EXCLUSIVEADDRUSE"):
            self.socket.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        # skip HTTPServer.server_bind: its getfqdn() can stall on a DNS lookup
        socketserver.TCPServer.server_bind(self)
        self.server_name, self.server_port = self.server_address[:2]

    @property
    def port(self) -> int:
        return self.server_address[1]

    def gpus(self) -> list:
        with self._gpus_lock:
            if self._gpus is None:
                self._gpus = sysinfo.gpus()
            return self._gpus

    def latest_version(self) -> str | None:
        """From the update check's cache; refreshed in the background when stale."""
        from .. import update

        cached = update._read_cache()
        if os.environ.get(update.NO_CHECK_ENV, "").strip() in ("", "0") and (
            time.time() - cached.get("checked", 0) > update.CHECK_EVERY_S
        ):
            if self._update_thread is None or not self._update_thread.is_alive():
                latest = cached.get("latest")
                self._update_thread = threading.Thread(
                    target=lambda: update._write_cache(
                        update.latest_version(timeout=3) or latest
                    ),
                    daemon=True,
                )
                self._update_thread.start()
        return cached.get("latest")


def make_server(cfg: dict, token: str | None = None) -> HelperServer:
    """Bind cfg['port'], or the next free one (up to PORT_TRIES ports; 0 = any)."""
    port = int(cfg["port"])
    tries = 1 if port == 0 else PORT_TRIES
    last = None
    for p in range(port, port + tries):
        try:
            return HelperServer(p, cfg, token)
        except OSError as e:
            last = e
            log.debug("port %d: %s", p, e)
    raise OSError(
        f"no free port in {port}-{port + tries - 1} on 127.0.0.1 ({last}); "
        "is another spimprep serve running? Use --port to pick another range."
    )


class Handler(BaseHTTPRequestHandler):
    server: HelperServer
    server_version = f"spimprep-serve/{__version__}"
    protocol_version = "HTTP/1.1"

    # ---- logging --------------------------------------------------------------

    def log_message(self, fmt, *args):
        log.debug("%s " + fmt, self.address_string(), *args)

    # ---- checks -----------------------------------------------------------------

    def _allowed_origin(self) -> str | None:
        o = self.headers.get("Origin")
        return o if o is not None and o in self.server.origins else None

    def _guard(self) -> None:
        if not host_is_loopback(self.headers.get("Host")):
            raise HttpError(403, "bad_host", "Host must be 127.0.0.1 or localhost")
        origin = self.headers.get("Origin")
        if origin is not None and origin not in self.server.origins:
            raise HttpError(
                403,
                "bad_origin",
                f"origin {origin} is not allowed; add it with "
                "spimprep serve --allow-origin",
            )
        auth = self.headers.get("Authorization") or ""
        want = f"Bearer {self.server.token}"
        if not secrets.compare_digest(auth.encode(), want.encode()):
            raise HttpError(401, "bad_token", "missing or wrong token")

    # ---- responses ----------------------------------------------------------------

    def _cors(self) -> None:
        o = self._allowed_origin()
        if o:
            self.send_header("Access-Control-Allow-Origin", o)
            self.send_header(
                "Access-Control-Expose-Headers",
                "Content-Range, Content-Length, Accept-Ranges",
            )
        self.send_header("Vary", "Origin")

    def _send_json(self, obj, status: int = 200) -> None:
        body = json.dumps(obj).encode()
        self.send_response(status)
        self._cors()
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        if self.close_connection:
            self.send_header("Connection", "close")
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _send_error(self, e: HttpError) -> None:
        if e.status in (401, 403):
            log.warning(
                "refused %s %s (%s): %s",
                self.command,
                self.path.split("?")[0],
                self.headers.get("Origin") or "no origin",
                e,
            )
        if not self._body_read and (self.headers.get("Content-Length") or "0") != "0":
            self.close_connection = True  # unread body: don't reuse the connection
        body = {"error": str(e), "code": e.code}
        if e.field:
            body["field"] = e.field
        if getattr(e, "problems", None):
            body["problems"] = e.problems
        self._send_json(body, e.status)

    def _dispatch(self, method: str) -> None:
        self._body_read = False
        try:
            self._handle(method)
        finally:
            self._discard_body()

    def _discard_body(self) -> None:
        """Reads a body no endpoint read (e.g. `{}` sent to cancel), so the next
        request on this keep-alive connection doesn't start with it."""
        if self._body_read or self.close_connection:
            return
        try:
            n = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            n = -1
        if n == 0:
            return
        if 0 < n <= MAX_BODY:
            try:
                self.rfile.read(n)
                self._body_read = True
                return
            except OSError:
                pass
        self.close_connection = True

    def _handle(self, method: str) -> None:
        try:
            self._guard()
            url = urllib.parse.urlsplit(self.path)
            query = urllib.parse.parse_qs(url.query)
            self._route(method, url.path, query)
        except paths_mod.PathError as e:
            self._send_error(HttpError(e.status, e.code, str(e), e.field))
        except runs_mod.RunError as e:
            err = HttpError(e.status, e.code, str(e), e.field)
            err.problems = e.problems
            self._send_error(err)
        except HttpError as e:
            self._send_error(e)
        except (BrokenPipeError, ConnectionResetError):
            self.close_connection = True
        except Exception as e:  # noqa: BLE001
            log.exception("error in %s %s", method, self.path)
            try:
                self._send_error(HttpError(500, "internal", f"internal error: {e}"))
            except OSError:
                self.close_connection = True

    def do_GET(self):  # noqa: N802
        self._dispatch("GET")

    def do_HEAD(self):  # noqa: N802
        self._dispatch("HEAD")

    def do_POST(self):  # noqa: N802
        self._dispatch("POST")

    def do_PUT(self):  # noqa: N802
        self._dispatch("PUT")

    def do_DELETE(self):  # noqa: N802
        self._dispatch("DELETE")

    def do_OPTIONS(self):  # noqa: N802 - CORS (+ PNA/LNA) preflight
        origin = self._allowed_origin()
        if not host_is_loopback(self.headers.get("Host")) or origin is None:
            log.warning(
                "refused preflight from %s (Host %s)",
                self.headers.get("Origin") or "no origin",
                self.headers.get("Host"),
            )
            self.send_response(403)
            self.send_header("Vary", "Origin")
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        self.send_response(204)
        self._cors()
        self.send_header("Access-Control-Allow-Methods", "GET, HEAD, POST, OPTIONS")
        self.send_header(
            "Access-Control-Allow-Headers", "Authorization, Content-Type, Range"
        )
        self.send_header("Access-Control-Max-Age", "600")
        if self.headers.get("Access-Control-Request-Private-Network"):
            self.send_header("Access-Control-Allow-Private-Network", "true")
        if self.headers.get("Access-Control-Request-Local-Network"):
            self.send_header("Access-Control-Allow-Local-Network", "true")
        self.send_header("Content-Length", "0")
        self.end_headers()

    # ---- routing ----------------------------------------------------------------

    def _route(self, method: str, path: str, query: dict) -> None:
        if path.startswith("/files/"):
            self._allow(method, "GET", "HEAD")
            return self._file(paths_mod.url_to_path(path[len("/files/") :]))
        routes = {
            "/api/version": (("GET",), self._version),
            "/api/fs/roots": (("GET",), self._fs_roots),
            "/api/fs": (("GET",), self._fs),
            "/api/check": (("POST",), self._check),
            "/api/runs": (("GET", "POST"), self._runs),
            "/api/queue": (("GET", "POST"), self._queue),
            "/api/update": (("GET", "POST"), self._update),
        }
        m = _RUN_RE.match(path)
        if m:
            rid, action = m.group(1), m.group(2) or ""
            if action == "cancel":
                self._allow(method, "POST")
                return self._send_json(self.server.runs.cancel(rid), 202)
            self._allow(method, "GET")
            if action == "":
                return self._send_json(self.server.runs.view(rid))
            if action == "events":
                return self._events(rid, query)
            if action == "qc":
                return self._send_json(self.server.runs.qc_summary(rid))
            if action == "report":
                return self._report(rid)
            raise HttpError(404, "not_found", f"no such endpoint: {path}")
        if path not in routes:
            raise HttpError(404, "not_found", f"no such endpoint: {path}")
        methods, fn = routes[path]
        self._allow(method, *methods)
        fn(query)

    def _allow(self, method: str, *methods: str) -> None:
        if method not in methods:
            raise HttpError(
                405, "method", f"{method} not allowed here (use {', '.join(methods)})"
            )

    def _body(self) -> dict:
        try:
            n = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            raise HttpError(400, "bad_request", "bad Content-Length") from None
        if n > MAX_BODY:
            raise HttpError(413, "too_large", "request body too large")
        raw = self.rfile.read(n) if n else b""
        self._body_read = True
        try:
            data = json.loads(raw or b"{}")
        except ValueError:
            raise HttpError(422, "bad_json", "the body must be JSON") from None
        if not isinstance(data, dict):
            raise HttpError(422, "bad_json", "the body must be a JSON object")
        return data

    # ---- endpoints ----------------------------------------------------------------

    def _version(self, query) -> None:
        from ..config import available_cpus

        gpus = self.server.gpus()
        self._send_json(
            {
                "api_version": API_VERSION,
                "spimprep_version": __version__,
                "latest_version": self.server.latest_version(),
                "features": sysinfo.features(gpus),
                "platform": sysinfo.platform_info(),
                "cpus": available_cpus(),
                "memory_bytes": sysinfo.memory_bytes(),
                "gpus": gpus,
                "roots": self.server.roots,
                "max_runs": self.server.cfg.get("max_runs", 1),
                "work_root": self.server.cfg.get("work_root"),
                "clean_work": self.server.cfg.get("clean_work", False),
                "queue": self.server.runs.queue_view(),
            }
        )

    def _fs_roots(self, query) -> None:
        roots = self.server.roots
        self._send_json(
            {
                "roots": paths_mod.starting_points(roots),
                "recent": self.server.recent.visible(roots),
            }
        )

    def _fs(self, query) -> None:
        path = (query.get("path") or [None])[0]
        real = paths_mod.resolve(path, self.server.roots)
        listing = paths_mod.list_dir(real)
        if self.server.roots is not None and listing["parent"] is not None:
            if not any(
                paths_mod.is_within(listing["parent"], r) for r in self.server.roots
            ):
                listing["parent"] = None
        self._send_json(listing)

    def _check(self, query) -> None:
        req = self._body()
        roots = self.server.roots
        input_dir = paths_mod.resolve(req.get("input"), roots, "input")
        if not os.path.isdir(input_dir):
            raise HttpError(404, "not_found", f"no such folder: {input_dir}", "input")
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
            raise HttpError(
                422,
                "bad_value",
                f"formats must be a list of {sorted(check_mod.OUTPUT_RATIO)}",
                "formats",
            )
        channels = req.get("channels")
        if channels is not None and not (
            isinstance(channels, list) and all(isinstance(c, str) for c in channels)
        ):
            raise HttpError(
                422, "bad_value", "channels must be a list of names", "channels"
            )
        result = check_mod.check_acquisition(
            input_dir, output=output, work=work, formats=formats, channels=channels
        )
        self.server.recent.add(input_dir)
        self._send_json(result)

    def _runs(self, query) -> None:
        mgr = self.server.runs
        if self.command == "GET":
            return self._send_json({"runs": mgr.list(), "queue": mgr.queue_view()})
        req = self._body()

        def check(input_dir, output, work, formats, channels):
            return check_mod.check_acquisition(
                input_dir, output=output, work=work, formats=formats, channels=channels
            )

        cfg = self.server.cfg
        prepared = runs_mod.prepare(
            req,
            self.server.roots,
            check,
            {"work_root": cfg.get("work_root"), "clean_work": cfg.get("clean_work")},
        )
        with self.server.submit_lock:
            if self.server.updating:
                raise HttpError(
                    409, "updating", "spimprep is being updated; start the run after"
                )
            run = mgr.submit(prepared)
        self.server.recent.add(prepared["input"])
        self._send_json(run, 201)

    def _queue(self, query) -> None:
        mgr = self.server.runs
        if self.command == "GET":
            return self._send_json(mgr.queue_view())
        req = self._body()
        paused = req.get("paused")
        if not isinstance(paused, bool) or set(req) != {"paused"}:
            raise HttpError(
                422, "bad_value", 'the body must be {"paused": true|false}', "paused"
            )
        if not paused and self.server.updating:
            raise HttpError(
                409, "updating", "spimprep is being updated; start the queue after"
            )
        self._send_json(mgr.set_paused(paused))

    def _update(self, query) -> None:
        su = self.server.selfupdate
        if self.command == "GET":
            return self._send_json(su.view())
        self._body()
        try:
            result = su.start(self.server.claim_update)
        except selfupdate.UpdateError as e:
            body = {"error": str(e), "code": e.code, **e.extra}
            if e.status == 409:
                log.info("update refused: %s", e)
            return self._send_json(body, e.status)
        self._send_json(result, 202)

    def _events(self, rid: str, query) -> None:
        mgr = self.server.runs
        mgr.get(rid)  # 404 before the headers
        try:
            since = int((query.get("since") or ["0"])[0])
        except ValueError:
            raise HttpError(
                422, "bad_value", "since must be an integer", "since"
            ) from None
        self.send_response(200)
        self._cors()
        self.send_header("Content-Type", "application/x-ndjson; charset=utf-8")
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Transfer-Encoding", "chunked")
        self.end_headers()
        for data in mgr.follow(rid, since, stop=self.server.stopping):
            self.wfile.write(b"%x\r\n%s\r\n" % (len(data), data))
            self.wfile.flush()
        self.wfile.write(b"0\r\n\r\n")
        self.wfile.flush()

    def _report(self, rid: str) -> None:
        path = self.server.runs.qc_report(rid)
        body = path.read_bytes()
        self.send_response(200)
        self._cors()
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _file(self, path: str) -> None:
        real = paths_mod.resolve(path, self.server.roots)
        if not os.path.isfile(real):
            raise HttpError(404, "not_found", f"no such file: {path}", "path")
        try:
            f = open(real, "rb")  # noqa: SIM115
        except PermissionError as e:
            raise HttpError(403, "permission", str(e), "path") from e
        with f:
            st = os.fstat(f.fileno())
            size = st.st_size
            start, end, partial = 0, size - 1, False
            rng = self.headers.get("Range")
            if rng:
                m = _RANGE_RE.match(rng.strip())
                if m and (m.group(1) or m.group(2)):  # one range; else serve all
                    a, b = m.group(1), m.group(2)
                    if a:
                        start = int(a)
                        end = min(int(b), size - 1) if b else size - 1
                    else:  # suffix: the last b bytes
                        start = max(0, size - int(b))
                    if (
                        start >= size
                        or (a and b and int(b) < start)
                        or (not a and int(b) == 0)
                    ):
                        self.send_response(416)
                        self._cors()
                        self.send_header("Content-Range", f"bytes */{size}")
                        self.send_header("Content-Length", "0")
                        self.end_headers()
                        return
                    partial = True
            length = max(0, end - start + 1)
            ctype = mimetypes.guess_type(real)[0] or "application/octet-stream"
            self.send_response(206 if partial else 200)
            self._cors()
            self.send_header("Content-Type", ctype)
            self.send_header("Accept-Ranges", "bytes")
            self.send_header("Content-Length", str(length))
            self.send_header("Last-Modified", self.date_time_string(int(st.st_mtime)))
            self.send_header("Cache-Control", "no-store")
            if partial:
                self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
            self.end_headers()
            if self.command == "HEAD":
                return
            f.seek(start)
            left = length
            while left:
                chunk = f.read(min(left, CHUNK))
                if not chunk:
                    break
                self.wfile.write(chunk)
                left -= len(chunk)
            if left:  # file shrank: the client can't trust this response
                self.close_connection = True
