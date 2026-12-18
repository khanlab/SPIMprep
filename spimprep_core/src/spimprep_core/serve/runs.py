"""Runs of ``spimprep serve`` (browserlink.runs), with the spimprep adapter.

The queue, records, events, cancel and restart recovery are browserlink's;
what a run is (the request, the ``spimprep run`` command, QC) is in adapter.py.
"""

from __future__ import annotations

import sys
from pathlib import Path

from browserlink import runs as _core
from browserlink.events import EventsReader  # noqa: F401
from browserlink.runs import (  # noqa: F401
    ACTIVE,
    CANCEL_GRACE_S,
    CANCELLED,
    DONE,
    EVENTS,
    FAILED,
    FINISHED,
    INTERRUPTED,
    OUTPUT_LOG,
    POLL_S,
    QUEUED,
    RECORD,
    RUNNING,
    Progress,
    Run,
    RunError,
    new_id,
    utcnow,
)

from .adapter import (  # noqa: F401
    REQUEST_KEYS,
    STEP_WEIGHTS,
    SpimprepAdapter,
    known_key,
    prepare,
    run_args,
    work_for,
)


class RunManager(_core.RunManager):
    """browserlink's run manager running ``spimprep run`` (or ``program``)."""

    def __init__(
        self,
        state_root: Path,
        max_runs: int = 1,
        program: list[str] | None = None,
        cancel_grace: float = CANCEL_GRACE_S,
        env: dict | None = None,
        queue_mode: str = "auto",
        adapter=None,
    ):
        super().__init__(
            state_root,
            adapter
            or SpimprepAdapter(program or [sys.executable, "-m", "spimprep_core.cli"]),
            max_runs=max_runs,
            cancel_grace=cancel_grace,
            env=env,
            queue_mode=queue_mode,
        )

    @property
    def program(self) -> list[str]:
        return self.adapter.program

    @program.setter
    def program(self, value: list[str]) -> None:
        self.adapter.program = value
