"""Settings of ``spimprep serve``: built-in defaults, ``serve.yaml`` files, flags.

Read in this order, later ones winning (see docs/helper-api.md):

1. system-wide: ``/etc/spimprep/serve.yaml`` (Linux),
   ``/Library/Application Support/spimprep/serve.yaml`` (macOS),
   ``%PROGRAMDATA%\\spimprep\\serve.yaml`` (Windows);
2. per user: ``$XDG_CONFIG_HOME/spimprep/serve.yaml`` (default
   ``~/.config/spimprep/serve.yaml``),
   ``~/Library/Application Support/spimprep/serve.yaml``,
   ``%APPDATA%\\spimprep\\serve.yaml``;
3. ``--config FILE``;
4. flags.

``allow_origins`` from every source are *added* to the built-in list; the other
keys are replaced by later sources. The loading itself is browserlink's
(browserlink.config).
"""

from __future__ import annotations

import os
from pathlib import Path

from browserlink import config as _core
from browserlink.config import (  # noqa: F401
    CONFIG_NAME,
    DEFAULT_PORT,
    PORT_TRIES,
    QUEUE_MODES,
)

APP = "spimprep"

# always allowed: the public SPIM QC site and its local dev / preview servers
DEFAULT_ORIGINS = [
    "https://www.khanlab.ca",
    "http://localhost:5173",  # vite dev server
    "http://localhost:4173",  # vite preview
]
DEFAULT_SITE_URL = "https://www.khanlab.ca/mind-spim-qc/stitch.html"

DEFAULTS = {**_core.DEFAULTS, "site_url": DEFAULT_SITE_URL}


def system_config_files() -> list[Path]:
    return _core.system_config_files(APP)


def user_config_files() -> list[Path]:
    return _core.user_config_files(APP)


def state_dir() -> Path:
    """The user's state folder (recent folders, run records)."""
    return _core.state_dir(APP)


def _adapter():
    from .adapter import SpimprepAdapter

    return SpimprepAdapter()


def load(
    config_file: str | os.PathLike | None = None,
    overrides: dict | None = None,
) -> tuple[dict, list[str]]:
    """Resolved settings and the sources they came from (files, 'flags')."""
    return _core.load(
        config_file,
        overrides,
        adapter=_adapter(),
        system_files=system_config_files(),
        user_files=user_config_files(),
    )


def dump(cfg: dict, sources: list[str]) -> str:
    looked_for = system_config_files() + user_config_files()
    return _core.dump(cfg, sources, looked_for, "spimprep")
