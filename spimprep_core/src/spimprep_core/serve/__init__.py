"""``spimprep serve``: a local helper the SPIM QC site can talk to.

The helper is the browserlink package (server, security checks, config files,
folder browsing, file reads, runs and their queue, events, updates); this
package is spimprep's adapter for it (adapter.py: acquisition checks,
``spimprep run`` requests, QC, updates from PyPI) and keeps the module names
spimprep had before. See ``spimprep_core/docs/helper-api.md`` for the API.
"""

from __future__ import annotations

import browserlink
from browserlink import _ask_stop, helper_link, serve_until_stopped  # noqa: F401

from . import config


def run(
    config_file=None,
    overrides: dict | None = None,
    print_config: bool = False,
    token: str | None = None,
) -> int:
    from . import server
    from .adapter import SpimprepAdapter

    adapter = SpimprepAdapter()
    return browserlink.run(
        adapter,
        config_file,
        overrides,
        print_config=print_config,
        token=token,
        load=config.load,
        dump=config.dump,
        make_server=lambda cfg, tok: server.make_server(cfg, tok, adapter),
    )
