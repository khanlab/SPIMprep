"""End to end: ``spimprep serve`` + the SPIM QC raw tiles page in headless Chromium.

Makes the small synthetic Blaze acquisition, serves a build of the site
(khanlab/mind-spim-qc, ``npm run build``) on localhost, starts ``spimprep serve``
allowing that origin, and runs the site's ``scripts/helper-e2e.mjs`` with the
link the helper printed: connect, folder browser, check, Stitch, events, QC
report, Open result, cancel.

    python spimprep_core/tests/e2e/site_e2e.py SITE_CHECKOUT [--work DIR]

SITE_CHECKOUT needs ``node_modules`` (``npm ci``) and ``dist`` (``npm run
build``), and Chromium for Playwright (``npx playwright install chromium``, or
``CHROMIUM_PATH``). Not part of pytest; CI runs it in the ``site-e2e`` job.
"""

from __future__ import annotations

import argparse
import functools
import http.server
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

# small, fast settings for the synthetic data (tests/conftest.py small_cfg)
FAST_SET = {
    "workers": 2,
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
STAINS = "Abeta,PI"


def free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, fmt, *args):
        pass


def serve_site(dist: Path) -> tuple[http.server.ThreadingHTTPServer, int]:
    port = free_port()
    handler = functools.partial(QuietHandler, directory=str(dist))
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", port), handler)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    return srv, port


def start_helper(site_origin: str, env: dict) -> tuple[subprocess.Popen, str, list]:
    cmd = [
        sys.executable,
        "-m",
        "spimprep_core.cli",
        "serve",
        "--port",
        str(free_port()),
        "--allow-origin",
        site_origin,
        "--site-url",
        f"{site_origin}/stitch.html",
    ]
    print("$", " ".join(cmd), flush=True)
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        stdin=subprocess.DEVNULL,
        text=True,
        env=env,
        bufsize=1,
    )
    lines: list[str] = []
    link = None
    deadline = time.monotonic() + 60
    while time.monotonic() < deadline:
        line = proc.stdout.readline()
        if not line:
            break
        lines.append(line)
        print("  serve |", line.rstrip(), flush=True)
        m = re.search(r"(http\S+#helper=\S+)", line)
        if m:
            link = m.group(1)
            break
    if link is None:
        proc.kill()
        raise SystemExit("spimprep serve printed no link:\n" + "".join(lines))

    def drain():  # keep reading so the helper never blocks on a full pipe
        for ln in proc.stdout:
            lines.append(ln)

    threading.Thread(target=drain, daemon=True).start()
    return proc, link, lines


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("site", help="mind-spim-qc checkout with node_modules and dist")
    ap.add_argument("--work", help="folder for data, outputs and screenshots")
    a = ap.parse_args(argv)
    site = Path(a.site).resolve()
    dist = site / "dist"
    script = site / "scripts" / "helper-e2e.mjs"
    for p in (dist / "stitch.html", script, site / "node_modules"):
        if not p.exists():
            raise SystemExit(f"missing {p} (npm ci && npm run build in {site})")
    work = Path(a.work or tempfile.mkdtemp(prefix="spimprep-site-e2e-")).resolve()
    data = work / "data"
    shots = work / "screenshots"
    for d in (data, shots):
        d.mkdir(parents=True, exist_ok=True)

    from spimprep_core.testing import make_synthetic_blaze

    blaze = data / "blaze"
    if not blaze.exists():
        make_synthetic_blaze(blaze, grid=(2, 3))
    # outputs and helper state of an earlier run
    for old in [*data.glob("e2e*"), *(work / d for d in ("state", "config", "cache"))]:
        shutil.rmtree(old, ignore_errors=True)
    sets = work / "sets.txt"
    sets.write_text(
        "".join(f"{k}={json.dumps(v)}\n" for k, v in FAST_SET.items()),
        encoding="utf-8",
    )

    # the helper's state, config and cache in the work folder (not the user's)
    env = dict(os.environ)
    for var, sub in (
        ("XDG_STATE_HOME", "state"),
        ("XDG_CONFIG_HOME", "config"),
        ("XDG_CACHE_HOME", "cache"),
        ("LOCALAPPDATA", "localappdata"),
        ("APPDATA", "appdata"),
    ):
        env[var] = str(work / sub)
    env.setdefault("SPIMPREP_NO_UPDATE_CHECK", "1")

    site_srv, site_port = serve_site(dist)
    origin = f"http://localhost:{site_port}"
    helper, link, helper_lines = start_helper(origin, env)
    try:
        node = [
            "node",
            str(script),
            link,
            str(data),
            blaze.name,
            str(shots),
            str(sets),
            STAINS,
        ]
        print("$ node scripts/helper-e2e.mjs ...", flush=True)
        # the browser keeps the real cache folder (Playwright's browsers are there)
        rc = subprocess.call(node, cwd=site)
    finally:
        helper.terminate()
        try:
            helper.wait(30)
        except subprocess.TimeoutExpired:
            helper.kill()
        site_srv.shutdown()
        (work / "serve.log").write_text("".join(helper_lines), encoding="utf-8")
    print("helper output (last lines):")
    for ln in helper_lines[-15:]:
        print("  serve |", ln.rstrip())
    print(f"work folder: {work} (screenshots in {shots})")
    return rc


if __name__ == "__main__":
    sys.exit(main())
