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
keys are replaced by later sources.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import yaml

CONFIG_NAME = "serve.yaml"
DEFAULT_PORT = 8765
PORT_TRIES = 11  # 8765 .. 8775

# always allowed: the public SPIM QC site and its local dev / preview servers
DEFAULT_ORIGINS = [
    "https://www.khanlab.ca",
    "http://localhost:5173",  # vite dev server
    "http://localhost:4173",  # vite preview
]
DEFAULT_SITE_URL = "https://www.khanlab.ca/mind-spim-qc/stitch.html"

DEFAULTS = {
    "port": DEFAULT_PORT,
    "allow_origins": [],
    "roots": None,
    "max_runs": 1,
    "open_browser": False,
    "site_url": DEFAULT_SITE_URL,
    # runs: their work folders go to <work_root>/<output name>_work (null: next
    # to the output); clean_work deletes the large intermediate zarrs at the end
    "work_root": None,
    "clean_work": True,
    # manual: the queue starts paused and pauses again when it has run out;
    # runs start when the site (or POST /api/queue) starts it. auto: runs start
    # as soon as they are queued.
    "queue": "manual",
}
QUEUE_MODES = ("manual", "auto")


def _platform() -> str:
    if os.name == "nt":
        return "windows"
    return "macos" if sys.platform == "darwin" else "linux"


def system_config_files() -> list[Path]:
    plat = _platform()
    if plat == "windows":
        base = os.environ.get("PROGRAMDATA") or r"C:\ProgramData"
        return [Path(base) / "spimprep" / CONFIG_NAME]
    if plat == "macos":
        return [Path("/Library/Application Support/spimprep") / CONFIG_NAME]
    return [Path("/etc/spimprep") / CONFIG_NAME]


def user_config_files() -> list[Path]:
    plat = _platform()
    if plat == "windows":
        base = os.environ.get("APPDATA") or Path.home() / "AppData" / "Roaming"
        return [Path(base) / "spimprep" / CONFIG_NAME]
    if plat == "macos":
        return [
            Path.home() / "Library" / "Application Support" / "spimprep" / CONFIG_NAME
        ]
    base = os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config"
    return [Path(base) / "spimprep" / CONFIG_NAME]


def state_dir() -> Path:
    """The user's state folder (recent folders; run records in #102)."""
    plat = _platform()
    if plat == "windows":
        base = os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local"
        return Path(base) / "spimprep"
    if plat == "macos":
        return Path.home() / "Library" / "Application Support" / "spimprep"
    base = os.environ.get("XDG_STATE_HOME") or Path.home() / ".local" / "state"
    return Path(base) / "spimprep"


def _validate(d, source: str) -> dict:
    if d is None:
        return {}
    if not isinstance(d, dict):
        raise ValueError(f"{source}: expected a mapping of settings")
    unknown = set(d) - set(DEFAULTS)
    if unknown:
        raise ValueError(
            f"{source}: unknown setting(s) {sorted(unknown)}; "
            f"known: {sorted(DEFAULTS)}"
        )
    out = dict(d)
    if "port" in out and not (
        isinstance(out["port"], int) and 0 <= out["port"] <= 65535
    ):
        raise ValueError(f"{source}: port must be an integer 0-65535")
    if "max_runs" in out and not (
        isinstance(out["max_runs"], int) and out["max_runs"] >= 1
    ):
        raise ValueError(f"{source}: max_runs must be an integer >= 1")
    for key in ("allow_origins", "roots"):
        v = out.get(key)
        if isinstance(v, str):
            out[key] = [v]
        elif v is not None and not (
            isinstance(v, list) and all(isinstance(s, str) for s in v)
        ):
            raise ValueError(f"{source}: {key} must be a list of strings")
    for o in out.get("allow_origins") or []:
        if o == "*" or not o.startswith(("http://", "https://")) or o.endswith("/"):
            raise ValueError(
                f"{source}: allow_origins entries are origins like "
                f"https://example.org (no '*', no path or trailing /), got {o!r}"
            )
    if "site_url" in out and not (
        isinstance(out["site_url"], str)
        and out["site_url"].startswith(("http://", "https://"))
    ):
        raise ValueError(f"{source}: site_url must be an http(s) URL")
    if "work_root" in out and not (
        out["work_root"] is None
        or (isinstance(out["work_root"], str) and out["work_root"].strip())
    ):
        raise ValueError(f"{source}: work_root must be a folder (or null)")
    if "clean_work" in out and not isinstance(out["clean_work"], bool):
        raise ValueError(f"{source}: clean_work must be true or false")
    if "queue" in out and out["queue"] not in QUEUE_MODES:
        raise ValueError(f"{source}: queue must be one of {list(QUEUE_MODES)}")
    if out.get("roots") == []:
        out["roots"] = None
    return out


def load(
    config_file: str | os.PathLike | None = None,
    overrides: dict | None = None,
) -> tuple[dict, list[str]]:
    """Resolved settings and the sources they came from (files, 'flags')."""
    cfg = dict(DEFAULTS)
    origins = list(DEFAULT_ORIGINS)
    sources = []
    files = [p for p in system_config_files() + user_config_files() if p.is_file()]
    if config_file is not None:
        p = Path(config_file)
        if not p.is_file():
            raise FileNotFoundError(f"config file not found: {p}")
        files.append(p)
    layers = [
        (str(p), _validate(yaml.safe_load(p.read_text(encoding="utf-8")), str(p)))
        for p in files
    ]
    if overrides:
        layers.append(
            ("flags", _validate({k: v for k, v in overrides.items()}, "flags"))
        )
    for source, d in layers:
        if not d:
            continue
        sources.append(source)
        for k, v in d.items():
            if k == "allow_origins":
                origins += [o for o in v or [] if o not in origins]
            else:
                cfg[k] = v
    cfg["allow_origins"] = origins
    if cfg["roots"]:
        cfg["roots"] = [os.path.realpath(os.path.expanduser(r)) for r in cfg["roots"]]
    if cfg["work_root"]:
        cfg["work_root"] = os.path.abspath(os.path.expanduser(cfg["work_root"]))
    return cfg, sources


def dump(cfg: dict, sources: list[str]) -> str:
    head = "# spimprep serve settings, from: " + (
        ", ".join(sources) if sources else "built-in defaults"
    )
    head += "\n# looked for: " + ", ".join(
        str(p) for p in system_config_files() + user_config_files()
    )
    return head + "\n" + yaml.safe_dump(cfg, sort_keys=False)
