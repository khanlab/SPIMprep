"""Spike for the `spimprep serve` helper: can a page on the public site talk to a
server on the user's own computer, and how should that server protect itself?

Standard library only. Serves a fake subset of the planned API (docs/helper-api.md):

    GET  /api/version
    GET  /api/fs?path=DIR
    GET  /files/<absolute path>      (Range requests)
    POST /api/runs                   (fake run: emits progress events)
    GET  /api/runs/<id>/events       (NDJSON stream)

Security checks as planned: 127.0.0.1 only, Host header must be loopback
(DNS rebinding), Origin allowlist (CORS), bearer token on every request, and the
Private Network Access preflight header for Chrome.

    python helper_spike.py [--port 8765] [--allow-origin URL ...] [--token T]
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import secrets
import sys
import threading
import time
import urllib.parse
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

API_VERSION = 1
DEFAULT_ORIGINS = [
    "https://www.khanlab.ca",
    "http://localhost:5173",  # vite dev server
    "http://localhost:4173",  # vite preview
]

RUNS: dict[str, dict] = {}


class Handler(BaseHTTPRequestHandler):
    server_version = "spimprep-helper-spike"
    protocol_version = "HTTP/1.1"

    # ---- checks -------------------------------------------------------------

    def _origin(self) -> str | None:
        o = self.headers.get("Origin")
        return o if o in self.server.origins else None

    def _host_ok(self) -> bool:
        host = (self.headers.get("Host") or "").rsplit(":", 1)[0].strip("[]")
        return host in ("127.0.0.1", "localhost", "::1")

    def _cors(self) -> None:
        o = self._origin()
        if o:
            self.send_header("Access-Control-Allow-Origin", o)
            self.send_header("Vary", "Origin")
            self.send_header(
                "Access-Control-Expose-Headers", "Content-Range, Content-Length"
            )

    def _reject(self, code: int, why: str) -> None:
        self.log_message("reject %s: %s", code, why)
        body = json.dumps({"error": why}).encode()
        self.send_response(code)
        self._cors()
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _guard(self) -> bool:
        """Host, Origin and token checks for a real (non-preflight) request."""
        if not self._host_ok():
            self._reject(403, "Host must be 127.0.0.1 or localhost")
            return False
        origin = self.headers.get("Origin")
        if origin is not None and origin not in self.server.origins:
            self._reject(403, f"origin {origin} not allowed")
            return False
        auth = self.headers.get("Authorization", "")
        if not secrets.compare_digest(auth, f"Bearer {self.server.token}"):
            self._reject(401, "missing or wrong token")
            return False
        return True

    # ---- responses ----------------------------------------------------------

    def _json(self, obj, code: int = 200) -> None:
        body = json.dumps(obj).encode()
        self.send_response(code)
        self._cors()
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_OPTIONS(self):  # CORS (+ Private Network Access) preflight
        self.log_message(
            "preflight origin=%s pna=%s lna=%s",
            self.headers.get("Origin"),
            self.headers.get("Access-Control-Request-Private-Network"),
            self.headers.get("Access-Control-Request-Local-Network"),
        )
        if not self._host_ok() or not self._origin():
            self.send_response(403)
            self.send_header("Content-Length", "0")
            self.end_headers()
            return
        self.send_response(204)
        self._cors()
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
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

    def do_GET(self):
        if not self._guard():
            return
        url = urllib.parse.urlsplit(self.path)
        q = urllib.parse.parse_qs(url.query)
        if url.path == "/api/version":
            return self._json(
                {
                    "api_version": API_VERSION,
                    "spimprep_version": "spike",
                    "platform": platform.platform(),
                    "cpus": os.cpu_count(),
                    "gpus": [],
                }
            )
        if url.path == "/api/fs":
            p = Path(q.get("path", [str(Path.home())])[0])
            try:
                entries = [
                    {
                        "name": e.name,
                        "dir": e.is_dir(),
                        "size": e.stat().st_size if e.is_file() else None,
                    }
                    for e in sorted(os.scandir(p), key=lambda e: e.name)
                ]
            except OSError as e:
                return self._json({"error": str(e)}, 404)
            return self._json({"path": str(p.resolve()), "entries": entries})
        if url.path.startswith("/files/"):
            return self._file(urllib.parse.unquote(url.path[len("/files") :]))
        if url.path.startswith("/api/runs/") and url.path.endswith("/events"):
            return self._events(url.path.split("/")[3])
        self._json({"error": "not found"}, 404)

    def do_POST(self):
        if not self._guard():
            return
        if self.path == "/api/runs":
            n = int(self.headers.get("Content-Length") or 0)
            req = json.loads(self.rfile.read(n) or b"{}")
            rid = secrets.token_hex(4)
            RUNS[rid] = {"id": rid, "request": req, "started": time.time()}
            return self._json({"id": rid, "state": "queued"}, 201)
        self._json({"error": "not found"}, 404)

    def _file(self, path: str) -> None:
        p = Path(path)
        if not p.is_file():
            return self._json({"error": "no such file"}, 404)
        size = p.stat().st_size
        start, end = 0, size - 1
        rng = self.headers.get("Range")
        if rng and rng.startswith("bytes="):
            a, _, b = rng[6:].partition("-")
            start = int(a) if a else max(0, size - int(b))
            end = min(size - 1, int(b)) if (a and b) else end
        length = end - start + 1
        self.send_response(206 if rng else 200)
        self._cors()
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Length", str(length))
        if rng:
            self.send_header("Content-Range", f"bytes {start}-{end}/{size}")
        self.end_headers()
        with open(p, "rb") as f:
            f.seek(start)
            left = length
            while left:
                chunk = f.read(min(left, 1 << 20))
                if not chunk:
                    break
                self.wfile.write(chunk)
                left -= len(chunk)

    def _events(self, rid: str) -> None:
        """Fake progress as NDJSON over a chunked response (fetch streams it)."""
        if rid not in RUNS:
            return self._json({"error": "no such run"}, 404)
        self.send_response(200)
        self._cors()
        self.send_header("Content-Type", "application/x-ndjson")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Transfer-Encoding", "chunked")
        self.end_headers()

        def send(obj):
            line = (json.dumps(obj) + "\n").encode()
            self.wfile.write(f"{len(line):x}\r\n".encode() + line + b"\r\n")
            self.wfile.flush()

        steps = ["import", "flatfield", "register", "fuse", "qc"]
        for i, step in enumerate(steps):
            for f in (0.0, 0.5, 1.0):
                send(
                    {"type": "progress", "step": step, "fraction": f, "t": time.time()}
                )
                time.sleep(0.05)
        send({"type": "state", "state": "done"})
        self.wfile.write(b"0\r\n\r\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--allow-origin", action="append", default=[])
    ap.add_argument("--token")
    a = ap.parse_args()
    srv = ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    srv.daemon_threads = True
    srv.origins = set(DEFAULT_ORIGINS + a.allow_origin)
    srv.token = a.token or secrets.token_urlsafe(24)
    print(
        f"helper spike on http://127.0.0.1:{a.port}  token {srv.token}\n"
        f"open: https://www.khanlab.ca/mind-spim-qc/helper-spike.html"
        f"#helper=127.0.0.1:{a.port}&token={srv.token}",
        flush=True,
    )
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    sys.exit(main())
