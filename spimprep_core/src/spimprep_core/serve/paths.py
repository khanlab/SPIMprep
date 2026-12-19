"""Paths for the helper (browserlink.paths), and the Blaze folder hints of
``GET /api/fs`` (``blaze``: the folder holds Blaze tile files)."""

from __future__ import annotations

import os

from browserlink.paths import (  # noqa: F401
    RECENT_MAX,
    PathError,
    Recent,
    free_bytes,
    is_within,
    iso_time,
    list_dir,
    path_to_url,
    resolve,
    starting_points,
    url_to_path,
)

from ..io.blaze import PER_PLANE_RE, ZSTACK_RE

BLAZE_SCAN_LIMIT = 500  # entries looked at per sub-folder for the blaze hint


def is_blaze_name(name: str) -> bool:
    return bool(ZSTACK_RE.match(name) or PER_PLANE_RE.search(name))


def has_blaze_files(folder: str, limit: int = BLAZE_SCAN_LIMIT) -> bool:
    """Whether ``folder`` holds Blaze tile files (by name; first ``limit`` entries)."""
    try:
        with os.scandir(folder) as it:
            for i, e in enumerate(it):
                if i >= limit:
                    break
                if is_blaze_name(e.name):
                    return True
    except OSError:
        pass
    return False
