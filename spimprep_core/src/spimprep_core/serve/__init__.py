"""``spimprep serve``: a local helper the SPIM QC site can talk to.

See ``spimprep_core/docs/helper-api.md`` for the API and its security model. This
covers the server, its security checks, the config file, folder browsing, file
reads, acquisition checks (#101), runs (#102) and updates (#103).
"""

from __future__ import annotations

import signal
import sys
import threading
import urllib.parse

from . import config


def helper_link(site_url: str, port: int, token: str) -> str:
    """The site URL with ``#helper=127.0.0.1:PORT&token=...`` (fragment: never sent)."""
    base = site_url.split("#", 1)[0]
    frag = urllib.parse.urlencode(
        {"helper": f"127.0.0.1:{port}", "token": token}, safe=":"
    )
    return f"{base}#{frag}"


def _queue_text(mode: str) -> str:
    if mode == "manual":
        return "runs wait until you start the queue on the site"
    return "runs start as soon as they are queued"


def run(
    config_file=None,
    overrides: dict | None = None,
    print_config: bool = False,
    token: str | None = None,
) -> int:
    try:
        cfg, sources = config.load(config_file, overrides)
    except (OSError, ValueError) as e:
        sys.stderr.write(f"spimprep serve: {e}\n")
        return 2
    if print_config:
        sys.stdout.write(config.dump(cfg, sources))
        return 0

    from .server import make_server

    try:
        srv = make_server(cfg, token)
    except OSError as e:
        sys.stderr.write(f"spimprep serve: {e}\n")
        return 1
    link = helper_link(cfg["site_url"], srv.port, srv.token)
    roots = cfg["roots"]
    counts = srv.runs.load()
    sys.stdout.write(
        f"spimprep serve: listening on http://127.0.0.1:{srv.port} "
        f"(only this computer)\n"
        f"Files: {'only under ' + ', '.join(roots) if roots else 'all you can read'}\n"
        f"Allowed sites: {', '.join(cfg['allow_origins'])}\n"
        f"Runs: {cfg['max_runs']} at a time; records in {srv.runs.dir}\n"
        f"  queue: {_queue_text(cfg['queue'])}\n"
        f"  work folders: {cfg['work_root'] or 'next to the output'}"
        f"{' (intermediate files deleted at the end)' if cfg['clean_work'] else ''}\n"
    )
    if any(counts.values()):
        sys.stdout.write(
            f"  from before: {counts['queued']} queued again, "
            f"{counts['followed']} still running, "
            f"{counts['interrupted']} interrupted\n"
        )
    sys.stdout.write(
        f"\nOpen this link to connect (it holds this session's token; "
        f"don't share it):\n  {link}\n\nStop with Ctrl+C.\n"
    )
    sys.stdout.flush()
    if cfg["open_browser"]:
        import webbrowser

        webbrowser.open(link)
    return serve_until_stopped(srv)


def _ask_stop(n: int) -> bool:
    """Ctrl+C with active runs: ask in a terminal (a second Ctrl+C = yes)."""
    if not (sys.stdin and sys.stdin.isatty()):
        return True
    try:
        answer = input(
            f"\n{n} run{'s are' if n > 1 else ' is'} active. Stop "
            f"{'them' if n > 1 else 'it'} and quit? [y/N] "
        )
    except (KeyboardInterrupt, EOFError):
        sys.stdout.write("\n")
        return True
    return answer.strip().lower() in ("y", "yes")


def serve_until_stopped(srv) -> int:
    """Serve in a thread; the main thread waits for Ctrl+C or SIGTERM."""
    thread = threading.Thread(
        target=srv.serve_forever, kwargs={"poll_interval": 0.5}, daemon=True
    )
    thread.start()
    terminated = srv.quit  # SIGTERM, or the helper updated itself

    def on_term(signum, frame):
        terminated.set()

    try:
        signal.signal(signal.SIGTERM, on_term)
    except (ValueError, OSError):  # not the main thread
        pass
    try:
        while True:
            try:
                while not terminated.wait(0.5):
                    pass
                break  # SIGTERM: stop without asking
            except KeyboardInterrupt:
                n = len(srv.runs.active())
                if n == 0 or _ask_stop(n):
                    break
                sys.stdout.write("spimprep serve: still running\n")
                sys.stdout.flush()
        n = len(srv.runs.active())
        if n:
            sys.stdout.write(f"spimprep serve: stopping {n} run(s)...\n")
            sys.stdout.flush()
        srv.runs.shutdown()
        msg = srv.selfupdate.exit_message
        sys.stdout.write((msg or "spimprep serve: stopped") + "\n")
    finally:
        srv.stopping.set()
        srv.shutdown()
        srv.server_close()
    return 0
