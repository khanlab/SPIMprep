"""The ``spimprep serve`` HTTP server: browserlink's server with the spimprep
adapter (see browserlink.server for the security checks)."""

from __future__ import annotations

from browserlink import server as _core
from browserlink.server import (  # noqa: F401
    API_VERSION,
    LOOPBACK_HOSTS,
    Handler,
    HttpError,
    host_is_loopback,
)

from .config import state_dir
from .selfupdate import SelfUpdate


class HelperServer(_core.HelperServer):
    selfupdate_cls = SelfUpdate


def make_server(cfg: dict, token: str | None = None, adapter=None) -> HelperServer:
    """Bind cfg['port'], or the next free one (up to PORT_TRIES ports; 0 = any)."""
    if adapter is None:
        from .adapter import SpimprepAdapter

        adapter = SpimprepAdapter()
    adapter.configure(cfg)
    return _core.make_server(cfg, adapter, state_dir(), token, HelperServer)
