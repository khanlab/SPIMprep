"""Paths for the helper: URL paths, the ``roots`` restriction, folder listings.

Paths in the API are absolute and native to the helper's OS. In ``/files`` URLs
the path follows ``/files/`` URL-encoded: ``/files/D%3A/data/x.tif`` on Windows,
``/files/data/x.tif`` for ``/data/x.tif`` elsewhere.
"""

from __future__ import annotations

import json
import ntpath
import os
import re
import shutil
import string
import sys
import threading
import urllib.parse
from datetime import datetime, timezone
from pathlib import Path

from ..io.blaze import PER_PLANE_RE, ZSTACK_RE

BLAZE_SCAN_LIMIT = 500  # entries looked at per sub-folder for the blaze hint
RECENT_MAX = 20

_DRIVE_RE = re.compile(r"^[A-Za-z]:([\\/]|$)")


class PathError(Exception):
    """A path the request may not use: ``status`` 403/404/422, ``code`` slug."""

    def __init__(self, status: int, code: str, message: str, field: str | None = None):
        super().__init__(message)
        self.status, self.code, self.field = status, code, field


def url_to_path(rest: str, windows: bool | None = None) -> str:
    """The native path of the URL part after ``/files/`` (still %-encoded)."""
    windows = os.name == "nt" if windows is None else windows
    raw = urllib.parse.unquote(rest)
    if windows:
        if _DRIVE_RE.match(raw):
            path = raw
        elif raw.startswith(("//", "\\\\")):  # UNC: //server/share/...
            path = raw
        else:
            raise PathError(
                422, "bad_path", f"not an absolute Windows path: {raw!r}", "path"
            )
        return ntpath.normpath(path)
    return "/" + raw.lstrip("/")


def path_to_url(path: str, windows: bool | None = None) -> str:
    """Inverse of :func:`url_to_path` (for tests and links)."""
    windows = os.name == "nt" if windows is None else windows
    p = path.replace("\\", "/") if windows else path
    return "/files/" + urllib.parse.quote(p.lstrip("/") if not windows else p)


def iso_time(ts: float) -> str:
    return (
        datetime.fromtimestamp(ts, timezone.utc)
        .isoformat(timespec="seconds")
        .replace("+00:00", "Z")
    )


def _norm(p: str) -> str:
    return os.path.normcase(os.path.realpath(p))


def is_within(path: str, root: str) -> bool:
    """``path`` is ``root`` or inside it, after resolving symlinks."""
    a, b = _norm(path), _norm(root)
    try:
        return os.path.commonpath([a, b]) == b
    except ValueError:  # different drives
        return False


def resolve(path, roots: list | None, field: str = "path") -> str:
    """Absolute, symlink-resolved path, allowed by ``roots`` (None: any)."""
    if not isinstance(path, str) or not path:
        raise PathError(422, "missing", f"{field} is required", field)
    if not os.path.isabs(path) or (os.name == "nt" and not ntpath.splitdrive(path)[0]):
        raise PathError(422, "bad_path", f"{field} must be an absolute path", field)
    real = os.path.realpath(path)
    if roots is not None and not any(is_within(real, r) for r in roots):
        raise PathError(
            403, "outside_roots", f"{path} is outside the allowed folders", field
        )
    return real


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


def free_bytes(path: str) -> int | None:
    """Free space where ``path`` is (or would be: its nearest existing parent)."""
    p = Path(path)
    for cand in (p, *p.parents):
        try:
            return shutil.disk_usage(cand).free
        except OSError:
            continue
    return None


def list_dir(path: str) -> dict:
    p = Path(path)
    if not p.exists():
        raise PathError(404, "not_found", f"no such folder: {path}", "path")
    if not p.is_dir():
        raise PathError(422, "not_a_folder", f"not a folder: {path}", "path")
    entries = []
    blaze_here = False
    try:
        it = list(os.scandir(p))
    except PermissionError as e:
        raise PathError(403, "permission", str(e), "path") from e
    for e in it:
        try:
            is_dir = e.is_dir()
            st = e.stat()
        except OSError:  # broken link, no permission
            entries.append({"name": e.name, "kind": "other"})
            continue
        item = {"name": e.name, "mtime": iso_time(st.st_mtime)}
        if is_dir:
            item["kind"] = "dir"
            item["blaze"] = has_blaze_files(e.path)
        else:
            item["kind"] = "file" if e.is_file() else "other"
            item["size"] = st.st_size
            blaze_here = blaze_here or is_blaze_name(e.name)
        entries.append(item)
    entries.sort(key=lambda d: (d["kind"] != "dir", d["name"].lower()))
    parent = str(p.parent) if p.parent != p else None
    return {
        "path": str(p),
        "parent": parent,
        "blaze": blaze_here,
        "free_bytes": free_bytes(str(p)),
        "entries": entries,
    }


def _windows_drives() -> list[str]:
    if hasattr(os, "listdrives"):  # Python 3.12+
        try:
            return list(os.listdrives())
        except OSError:
            pass
    return [f"{c}:\\" for c in string.ascii_uppercase if os.path.exists(f"{c}:\\")]


def _windows_volume_label(drive: str) -> str:
    try:
        import ctypes

        buf = ctypes.create_unicode_buffer(261)
        ok = ctypes.windll.kernel32.GetVolumeInformationW(  # type: ignore[attr-defined]
            ctypes.c_wchar_p(drive), buf, 261, None, None, None, None, 0
        )
        return buf.value if ok else ""
    except Exception:  # noqa: BLE001
        return ""


def starting_points(roots: list | None) -> list[dict]:
    """Folders the browser starts from: home and drives/volumes, or the roots."""
    out = []
    if roots is not None:
        cands = [(r, r) for r in roots]
    else:
        home = str(Path.home())
        cands = [(home, f"Home ({Path.home().name})")]
        if os.name == "nt":
            for d in _windows_drives():
                label = _windows_volume_label(d)
                name = d.rstrip("\\")
                cands.append((d, f"{name} ({label})" if label else name))
        elif sys.platform == "darwin":
            vols = (
                sorted(Path("/Volumes").glob("*")) if Path("/Volumes").is_dir() else []
            )
            cands += [(str(v), v.name) for v in vols if v.is_dir()]
            cands.append(("/", "/"))
        else:
            cands.append(("/", "/"))
    seen = set()
    for path, label in cands:
        if path in seen or not os.path.isdir(path):
            continue
        seen.add(path)
        out.append({"path": path, "label": label, "free_bytes": free_bytes(path)})
    return out


class Recent:
    """Recently used input/output folders, kept in the user's state folder."""

    def __init__(self, path: Path):
        self.path = path
        self._lock = threading.Lock()

    def load(self) -> list[str]:
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
            return [p for p in data if isinstance(p, str)]
        except Exception:  # noqa: BLE001 - missing or unreadable
            return []

    def add(self, folder: str) -> None:
        with self._lock:
            items = [folder] + [p for p in self.load() if p != folder]
            try:
                self.path.parent.mkdir(parents=True, exist_ok=True)
                tmp = self.path.with_suffix(f".{os.getpid()}.tmp")
                tmp.write_text(json.dumps(items[:RECENT_MAX]), encoding="utf-8")
                os.replace(tmp, self.path)
            except OSError:
                pass

    def visible(self, roots: list | None) -> list[str]:
        return [
            p
            for p in self.load()
            if os.path.isdir(p)
            and (roots is None or any(is_within(p, r) for r in roots))
        ]
