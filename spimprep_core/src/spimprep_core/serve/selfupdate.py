"""``GET``/``POST /api/update``: update spimprep from the browser.

``GET`` reports what ``spimprep update --dry-run`` would do. ``POST`` refuses
while runs are active (``409``), then runs the update command and stops the
helper; the user starts ``spimprep serve`` again (the site says so and
reconnects when it is back).

- Linux/macOS, and pip installs: the command runs in the helper, its output goes
  to the terminal and to ``update.log`` in the state folder. On success the
  helper exits; on failure it keeps running and ``GET`` shows the error.
- Windows with ``uv tool``: the files of the running spimprep can't be replaced,
  so the command runs in a new console window once the helper has exited.

While an update runs, new runs are refused (``409``, ``updating``).
"""

from __future__ import annotations

import logging
import subprocess
import sys
import threading
import time
from pathlib import Path

from .. import update

log = logging.getLogger("spimprep.serve")

EXIT_DELAY_S = 2.0  # time for the site to see "done" before the helper goes away
LOG_TAIL = 4000


class UpdateError(Exception):
    def __init__(self, status: int, code: str, message: str, extra: dict | None = None):
        super().__init__(message)
        self.status, self.code, self.extra = status, code, extra or {}


class SelfUpdate:
    """One update at a time; `quit` is set when the helper should exit."""

    def __init__(self, state_dir: Path, quit: threading.Event):
        self.log_path = Path(state_dir) / "update.log"
        self.quit = quit
        self.lock = threading.Lock()
        self.job: dict | None = None  # state, command, version, exit_code, ...
        self.exit_message: str | None = None

    @property
    def busy(self) -> bool:
        return self.job is not None and self.job["state"] in ("running", "handed_off")

    def view(self) -> dict:
        """GET: the current job, or a fresh check when there is none."""
        with self.lock:
            job = dict(self.job) if self.job else None
        if job and job["state"] != "failed":
            return {**job["status"], "job": _job_view(job, self.log_path)}
        st = update.status()
        if job:
            st["job"] = _job_view(job, self.log_path)
        return st

    def start(self, claim) -> dict:
        """POST. `claim(flag)` marks the helper as updating (new runs refused) or
        not, and returns the number of queued/running runs, atomically."""
        with self.lock:
            if self.busy:
                raise UpdateError(409, "updating", "an update is already running")
            n = claim(True)
            try:
                if n:
                    raise UpdateError(
                        409,
                        "runs_active",
                        f"{n} run{'s are' if n > 1 else ' is'} queued or running; "
                        "update when they have finished (or cancel them)",
                        {"active_runs": n},
                    )
                st = update.status()
                if st["latest"] is None:
                    raise UpdateError(
                        503,
                        "offline",
                        "could not reach PyPI to find the latest version",
                    )
                if not st["update_available"]:
                    raise UpdateError(
                        409,
                        "up_to_date",
                        f"spimprep {st['installed']} is up to date",
                        {"installed": st["installed"], "latest": st["latest"]},
                    )
                if st["command"] is None:
                    raise UpdateError(
                        422,
                        "cannot_update",
                        st["instructions"] or "this installation can't update itself",
                        {"instructions": st["instructions"]},
                    )
                try:
                    cmd = update.resolve(st["command"])
                except LookupError as e:
                    raise UpdateError(422, "no_uv", str(e)) from None
            except BaseException:
                claim(False)
                raise
            self.job = {
                "state": "running",
                "version": st["latest"],
                "command": st["command"],
                "command_line": st["command_line"],
                "started": time.time(),
                "exit_code": None,
                "status": st,
            }
            if st["replace_after_exit"]:
                update.run_after_exit(cmd)
                self.job["state"] = "handed_off"
                self._exit(
                    f"spimprep serve: the update to {st['latest']} continues in a new "
                    "window. When it has finished, start spimprep serve again."
                )
            else:
                threading.Thread(
                    target=self._run,
                    args=(cmd, claim),
                    name="spimprep-update",
                    daemon=True,
                ).start()
            return {
                **{k: self.job[k] for k in ("state", "version", "command")},
                "message": "the helper stops after the update; start spimprep serve "
                "again",
            }

    def _run(self, cmd: list[str], claim) -> None:
        job = self.job
        sys.stdout.write(
            f"spimprep serve: updating to {job['version']}: {job['command_line']}\n"
        )
        sys.stdout.flush()
        rc, error = None, None
        try:
            self.log_path.parent.mkdir(parents=True, exist_ok=True)
            with open(self.log_path, "w", encoding="utf-8", errors="replace") as f:
                f.write(f"$ {job['command_line']}\n")
                f.flush()
                proc = subprocess.Popen(
                    cmd,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    stdin=subprocess.DEVNULL,
                    text=True,
                    errors="replace",
                    bufsize=1,
                )
                for line in proc.stdout:
                    f.write(line)
                    f.flush()
                    sys.stdout.write("  " + line)
                    sys.stdout.flush()
                rc = proc.wait()
        except OSError as e:
            error = str(e)
        with self.lock:
            job["exit_code"] = rc
            job["finished"] = time.time()
            if rc == 0:
                job["state"] = "done"
            else:
                job["state"] = "failed"
                job["error"] = error or f"the update command exited with code {rc}"
        if rc == 0:
            self._exit(
                f"spimprep serve: updated to {job['version']}. "
                "Start it again with: spimprep serve",
                delay=EXIT_DELAY_S,
            )
        else:
            claim(False)
            sys.stdout.write(
                f"spimprep serve: update failed ({job['error']}); "
                f"see {self.log_path}. Still running.\n"
            )
            sys.stdout.flush()

    def _exit(self, message: str, delay: float = 0.5) -> None:
        self.exit_message = message

        def later():
            time.sleep(delay)
            self.quit.set()

        threading.Thread(target=later, daemon=True).start()


def _job_view(job: dict, log_path: Path) -> dict:
    out = {k: v for k, v in job.items() if k != "status"}
    try:
        text = log_path.read_text(encoding="utf-8", errors="replace")
        out["log"] = text[-LOG_TAIL:]
    except OSError:
        out["log"] = ""
    return out
