"""``GET``/``POST /api/update`` (browserlink.selfupdate), with spimprep's
names. See adapter.Updater for how spimprep updates itself."""

from __future__ import annotations

from browserlink import selfupdate as _core
from browserlink.selfupdate import LOG_TAIL, UpdateError  # noqa: F401

EXIT_DELAY_S = 2.0  # time for the site to see "done" before the helper goes away


class SelfUpdate(_core.SelfUpdate):
    @property
    def exit_delay(self) -> float:
        return EXIT_DELAY_S
