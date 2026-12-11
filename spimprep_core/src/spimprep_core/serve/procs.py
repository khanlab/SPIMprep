"""Process helpers for ``spimprep serve`` runs: start a run in its own process
group, tell whether a recorded process is still the same one, and stop it.

- POSIX: ``start_new_session`` (Ctrl+C in the helper's terminal doesn't reach
  the run); cancel = SIGTERM to the process group, then SIGKILL.
- Windows: ``CREATE_NEW_PROCESS_GROUP`` (Ctrl+C is ignored in the new group);
  cancel = CTRL_BREAK_EVENT to the group, then ``taskkill /T /F`` (the whole
  tree, so pool workers go too).

A process is identified by its pid *and* its start time (``start_token``), so a
recycled pid isn't mistaken for a run after a restart of the helper.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys

WINDOWS = os.name == "nt"


def popen_kwargs() -> dict:
    if WINDOWS:
        return {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP}
    return {"start_new_session": True}


def start_token(pid: int) -> str | None:
    """A string that identifies the process with this pid (its start time), or
    None when no such process runs (zombies count as gone). "?" when the
    platform can tell only that a process with this pid exists."""
    if pid is None or pid <= 0:
        return None
    if WINDOWS:
        return _win_start_token(pid)
    if sys.platform.startswith("linux"):
        try:
            with open(f"/proc/{pid}/stat", encoding="ascii", errors="replace") as f:
                stat = f.read()
        except OSError:
            return None
        fields = stat.rsplit(")", 1)[-1].split()
        # fields[0] is the state (field 3); starttime is field 22
        if fields[0] in ("Z", "X"):
            return None
        return fields[19]
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return None
    except PermissionError:
        return "?"
    return "?"


def same_process(pid: int | None, token: str | None) -> bool:
    now = start_token(pid) if pid else None
    if now is None:
        return False
    return token in (None, "?") or now in ("?", token)


def _win_start_token(pid: int) -> str | None:
    import ctypes
    from ctypes import wintypes

    k32 = ctypes.WinDLL("kernel32", use_last_error=True)
    k32.OpenProcess.restype = wintypes.HANDLE
    k32.OpenProcess.argtypes = (wintypes.DWORD, wintypes.BOOL, wintypes.DWORD)
    PROCESS_QUERY_LIMITED_INFORMATION = 0x1000
    h = k32.OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, False, pid)
    if not h:
        return None
    try:
        code = wintypes.DWORD()
        if not k32.GetExitCodeProcess(h, ctypes.byref(code)):
            return None
        if code.value != 259:  # STILL_ACTIVE
            return None
        ft = [wintypes.FILETIME() for _ in range(4)]
        if not k32.GetProcessTimes(h, *(ctypes.byref(x) for x in ft)):
            return "?"
        return str((ft[0].dwHighDateTime << 32) | ft[0].dwLowDateTime)
    finally:
        k32.CloseHandle(h)


def terminate_group(pid: int) -> None:
    """The polite stop: SIGTERM to the group (POSIX), CTRL_BREAK_EVENT (Windows)."""
    try:
        if WINDOWS:
            os.kill(pid, signal.CTRL_BREAK_EVENT)
        else:
            os.killpg(pid, signal.SIGTERM)
    except (ProcessLookupError, PermissionError, OSError):
        pass


def kill_group(pid: int) -> None:
    """The forced stop of the process and everything it started."""
    if WINDOWS:
        subprocess.run(
            ["taskkill", "/T", "/F", "/PID", str(pid)],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=False,
        )
        return
    try:
        os.killpg(pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError, OSError):
        pass
