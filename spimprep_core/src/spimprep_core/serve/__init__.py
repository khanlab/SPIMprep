"""``spimprep serve``: a local helper the SPIM QC site can talk to.

See ``spimprep_core/docs/helper-api.md`` for the API and its security model. This
part (#101) covers the server, its security checks, the config file, folder
browsing, file reads and acquisition checks; runs come in #102.
"""

from __future__ import annotations

import sys
import urllib.parse

from . import config


def helper_link(site_url: str, port: int, token: str) -> str:
    """The site URL with ``#helper=127.0.0.1:PORT&token=...`` (fragment: never sent)."""
    base = site_url.split("#", 1)[0]
    frag = urllib.parse.urlencode(
        {"helper": f"127.0.0.1:{port}", "token": token}, safe=":"
    )
    return f"{base}#{frag}"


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
    sys.stdout.write(
        f"spimprep serve: listening on http://127.0.0.1:{srv.port} "
        f"(only this computer)\n"
        f"Files: {'only under ' + ', '.join(roots) if roots else 'all you can read'}\n"
        f"Allowed sites: {', '.join(cfg['allow_origins'])}\n"
        f"\nOpen this link to connect (it holds this session's token; "
        f"don't share it):\n  {link}\n\nStop with Ctrl+C.\n"
    )
    sys.stdout.flush()
    if cfg["open_browser"]:
        import webbrowser

        webbrowser.open(link)
    try:
        srv.serve_forever(poll_interval=0.5)
    except KeyboardInterrupt:
        sys.stdout.write("\nspimprep serve: stopped\n")
    finally:
        srv.server_close()
    return 0
