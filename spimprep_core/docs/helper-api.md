# `spimprep serve`: local helper API (draft, version 1)

Status: **agreed design, version 1**. Implemented so far: the server,
security checks, config file, `/api/version`, `/api/fs`, `/files` and
`/api/check` (#101), and runs (#102), in `spimprep_core/serve/`. Updates
(#103) are not implemented yet. The browser findings come from the spike in
[`spike/`](../spike/README.md).

## Purpose

The SPIM QC site (static, on GitHub Pages) checks raw Blaze acquisitions in
the browser. Browsers can't start programs or see real file paths, so today
the site can only print a `spimprep run` command to copy. `spimprep serve`
is a small HTTP server on the user's own computer that the site can talk to:

- browse folders with their real paths (no copying paths by hand);
- read raw tiles and outputs (byte ranges), so the site's viewers work on
  files the helper can see;
- check an acquisition with spimprep's own reader;
- start, follow and cancel runs, and show their QC;
- update spimprep.

Without a helper the site keeps working as it does now. The helper serves no
web pages, only this API.

## Starting and connecting

```
spimprep serve [--port 8765] [--allow-origin URL ...] [--root DIR ...]
               [--max-runs 1] [--site-url URL] [--config FILE] [--open]
               [--print-config]
```

- Listens on **127.0.0.1 only**. Port 8765 by default; if it is taken, the
  next free one up to 8775. The port actually used is printed.
- Makes a new random **token** at every start and prints a link:

  ```
  https://www.khanlab.ca/mind-spim-qc/stitch.html#helper=127.0.0.1:8765&token=Zx3…
  ```

  The token is after `#`, so the browser never sends it to the web server
  (GitHub). `--open` opens the link in the default browser.
- The site reads `helper` and `token` from the fragment, removes them from the
  address bar, and keeps them in `sessionStorage` (this tab only). It then
  calls `GET /api/version`.
- Runs keep going when the browser tab closes; they stop if the helper is
  stopped (Ctrl+C asks first when runs are active).
- **One helper per user.** Config, state and runs live in the user's own
  folders. Several people can use one workstation (e.g. a shared Windows
  acquisition PC, usually one at a time): each starts their own helper. If
  another user's helper still holds the port (e.g. fast user switching), the
  next free port is used; tokens keep the two apart, since every local user can
  reach 127.0.0.1.

### Config file

Settings that rarely change go in a YAML file; flags override it.

```yaml
# serve.yaml
port: 8765
allow_origins: [https://www.khanlab.ca]   # added to the built-in list
roots: null          # null = unrestricted; or a list of folders
max_runs: 1
queue: manual        # manual: runs wait for POST /api/queue; auto: start at once
work_root: null      # runs' work folders: <work_root>/<output name>_work (null: next to the output)
clean_work: true     # default of a run's clean_work
open_browser: false
site_url: https://www.khanlab.ca/mind-spim-qc/stitch.html   # page the link opens
```

`allow_origins` from every file and flag are added to the built-in list; the
other keys are replaced by later sources. Unknown keys are an error.

Read in this order, later ones winning:

1. system-wide, for a lab-wide setup: `/etc/spimprep/serve.yaml` (Linux),
   `/Library/Application Support/spimprep/serve.yaml` (macOS),
   `%PROGRAMDATA%\spimprep\serve.yaml` (Windows);
2. per user: `$XDG_CONFIG_HOME/spimprep/serve.yaml` (default
   `~/.config/spimprep/serve.yaml`), `~/Library/Application Support/spimprep/serve.yaml`,
   `%APPDATA%\spimprep\serve.yaml`;
3. `--config FILE`;
4. flags.

`spimprep serve --print-config` shows the result and which files it came
from.

**Remote computers** (a workstation, a cluster node): run the helper there
and forward the port, e.g. `ssh -L 8765:127.0.0.1:8765 workstation`. To
the browser it is still 127.0.0.1, so nothing else changes.

## Security

The helper can read the user's files and run spimprep, so every request is
checked:

1. **Loopback only**: bound to 127.0.0.1, never 0.0.0.0.
2. **Host header** must be `127.0.0.1`, `localhost` or `[::1]`, with any
   port (so a forwarded port works). This blocks DNS rebinding, where a hostile
   site points its own name at 127.0.0.1.
3. **Origin allowlist**: `Origin`, when present, must be on the list
   (default: `https://www.khanlab.ca`, `http://localhost:5173`,
   `http://localhost:4173`; more with `--allow-origin`). Checked on the
   preflight **and on the request itself**, because simple GETs are not
   preflighted. Requests without `Origin` (curl, scripts) are allowed but
   still need the token.
4. **Token** on every request: `Authorization: Bearer <token>`, compared in
   constant time. Never in URLs (they end up in logs and history).
5. **CORS**: `Access-Control-Allow-Origin` echoes the allowed origin (never
   `*`), with `Vary: Origin`. Preflights also answer the Private Network
   Access header (`Access-Control-Allow-Private-Network: true`) for older
   Chromium versions.
6. **No arbitrary commands**: runs are built from validated fields into a
   `spimprep run` argument list; no shell.
7. **Files**: read-only and **unrestricted by default**: whatever the user
   can read (it is their own computer, behind the token). `--root DIR`
   (repeatable, or `roots:` in the config) limits `/api/fs` and `/files` to
   those folders (after resolving symlinks), e.g. on a shared server.

Browser side (from the spike, Chrome 159 and Firefox on Linux): a public site
needs the user's **"local network access"** permission to reach 127.0.0.1. Until it's granted,
`fetch` fails with `TypeError` before anything reaches the helper. The site
must explain this ("allow access to apps on this device") when a helper link
is present but requests fail that way.

## Conventions

- JSON in and out (`Content-Type: application/json`), UTF-8.
- Paths are absolute, native to the helper's OS (`D:\data\brain1` on Windows),
  in JSON strings. In `/files` URLs the path is URL-encoded after `/files/`
  (`/files/D%3A/data/...` on Windows, `/files/data/...` elsewhere).
- Times are ISO 8601 UTC strings; sizes in bytes.
- Errors: `{"error": "message", "code": "slug", "field": "name"?}` with
  401 (token), 403 (origin, host, outside roots), 404, 409 (wrong state, e.g.
  cancelling a finished run), 422 (invalid request).

## Versioning

`api_version` is an integer. Adding fields or endpoints doesn't change it;
removing or changing them does. The site supports the current and the
previous version; for anything else it shows the update command. Optional
abilities are listed in `features` so the site can hide what isn't there.

## Endpoints

### `GET /api/version`

```json
{
  "api_version": 1,
  "spimprep_version": "0.2.0",
  "latest_version": "0.2.0",
  "features": ["runs", "check", "files", "update", "imaris", "gpu"],
  "platform": {"os": "Windows", "release": "10", "machine": "AMD64", "python": "3.12.8"},
  "cpus": 32,
  "memory_bytes": 137438953472,
  "gpus": [{"name": "NVIDIA RTX A5000", "memory_bytes": 25769803776}],
  "roots": null,
  "max_runs": 1,
  "work_root": null,
  "clean_work": true,
  "queue": {"mode": "manual", "paused": true, "queued": 0, "running": 0}
}
```

`latest_version` comes from the cached update check (may be `null`). `gpus`
comes from `nvidia-smi` (no CUDA in the helper). `roots` is `null` when not
restricted. `features` lists what this helper offers: `check` and `files`
always, `imaris` when h5py is installed, `gpu` when there is an NVIDIA GPU and
CuPy; `runs` and `update`; `queue` (`POST /api/queue`, below) and
`work_root` (the `work_root` and `clean_work` defaults) in helpers that have
them.

### `GET /api/fs/roots`

Starting points for the folder browser: home, drives (Windows: `C:\`, `D:\`…;
macOS: `/Volumes/*`), `--root` folders, and recently used input/output
folders.

```json
{"roots": [{"path": "D:\\", "label": "D: (Data)", "free_bytes": 3.1e12}],
 "recent": ["D:\\data\\brain1"]}
```

### `GET /api/fs?path=PATH`

```json
{
  "path": "D:\\data",
  "parent": "D:\\",
  "blaze": false,
  "free_bytes": 3100000000000,
  "entries": [
    {"name": "brain1", "kind": "dir", "mtime": "…", "blaze": true},
    {"name": "notes.txt", "kind": "file", "size": 120, "mtime": "…"}
  ]
}
```

`blaze` is `true` for folders that contain Blaze tile files (checked by name
on the first 500 entries, cheap), so the browser can mark acquisitions; the
top-level `blaze` is the same for the listed folder itself. Folders come
first. `parent` is `null` at the top of a drive or of a `--root` folder.

### `POST /api/check`

Runs spimprep's own reader on a folder (the same code as `spimprep import`):
the definitive answer to "will spimprep accept this?".

Request: `{"input": "D:\\data\\brain1"}`, optionally with `output`, `work`,
`formats` and `channels` as for runs (for the disk estimate, an existing
output and the number of channel names).

```json
{
  "ok": true,
  "acquisition": {
    "prefix": "13-39-33_brain1",
    "tiles": [4, 47], "channels": ["C00", "C01", "C02"],
    "shape_zyx": [1718, 2560, 224], "spacing_zyx_um": [4.0, 1.625, 1.625],
    "bytes": 1112000000000
  },
  "problems": [{"level": "error", "text": "3 tile files missing, e.g. …"}],
  "disk": {"work_bytes": 1.02e12, "output_bytes": 3.2e11, "formats": ["ome_zarr"],
           "free_bytes": 3.1e12, "work_free_bytes": 3.1e12}
}
```

`acquisition` also has `n_tiles`, `channel_ids` and `pixel_type`. A folder
spimprep can't read gives `200` with `ok: false` and the reader's error in
`problems`. The disk estimate is rough: uncompressed sizes scaled by the
compression measured on a whole brain (`spimprep_core/serve/check.py`);
`free_bytes` is where the output goes (next to the input without `output`). Too
little space is a `warning`, an existing output an `error`.

The browser keeps doing its own pixel-level checks (montage, side views)
through `/files`.

### `GET /files/{path}` (and `HEAD`)

Read-only file access with `Range: bytes=a-b` (also `a-` and `-n`) → `206`
with `Content-Range`; a range past the end → `416`; several ranges → the whole
file (`200`).
Exposes `Content-Range` and `Content-Length` to the page. Used by the site's
TIFF reader (raw tiles) and zarr reader (outputs) instead of dropped files. In
the spike, 20 reads of a 1.1 MB plane ran at about 100 MB/s from a local disk.

### `POST /api/runs`

```json
{
  "input": "D:\\data\\brain1",
  "output": "D:\\data\\brain1.ome.zarr",
  "formats": ["ome_zarr"],
  "channels": ["YOPRO", "Abeta", "Iba1"],
  "work": null,
  "clean_work": false,
  "set": {"fusion.backend": "cupy"}
}
```

- `formats`: `ome_zarr` and/or `imaris`; `null` = from the output suffix.
- `channels`: stain names (optional).
- `work`: work folder (default: `<work_root>/<output name>_work` when the
  helper has a `work_root`, else next to the output, as for `spimprep run`).
- `clean_work`: delete the intermediate zarrs at the end (default: the
  helper's `clean_work`, `true` unless set).
- `set`: any config keys (`--set key=value`), validated against the known
  config before the run is queued.

Returns `201`:

```json
{"id": "r-20261211-1427-3fa2", "state": "queued", "position": 0,
 "work": "D:\\data\\brain1_work", "command": ["spimprep", "run", "…"]}
```

`422` if the input fails the check (the error then has the check's
`problems`), the output exists, the output has no known suffix and `formats`
is `null`, or a field or `set` key is unknown. `409` if a queued or running
run writes to the same output or work folder. Warnings from the check become
`note` events of the run.

`command` is what to type to run the same thing by hand. The helper runs it as
`<its own Python> -m spimprep_core.cli run …` (the same install), with
`--events` pointing into the run's folder, stdout and stderr in its
`output.log`, in a process group of its own (so Ctrl+C in the helper's
terminal doesn't reach it).

### `GET /api/runs`, `GET /api/runs/{id}`

```json
{
  "id": "r-20261211-1427-3fa2",
  "state": "running",
  "input": "…", "output": "…", "work": "…",
  "created": "…", "started": "…", "finished": null,
  "step": "fuse", "fraction": 0.41, "step_fraction": 0.12,
  "steps": {"import": {"seconds": 1920}, "flatfield": {"seconds": 534}},
  "qc": null,
  "error": null,
  "exit_code": null,
  "outputs": {"ome_zarr": "…"}, "formats": null, "channels": ["…"],
  "notes": [{"t": "…", "message": "queued again after …"}],
  "last_seq": 412,
  "command": ["spimprep", "run", "…"],
  "spimprep_version": "0.2.0"
}
```

`GET /api/runs` gives `{"runs": [...], "queue": {...}}` (runs newest first;
`queue` as `GET /api/queue`). Queued runs also have
`position` (0 = next). `step` is the innermost step that has started and not
ended. `step_fraction` is `done/total` of its latest progress event (for steps
with stages, of the current stage). `fraction` is a rough share of the whole
run: finished steps plus the current one, weighted by a whole-brain run's step
times (import 41%, flatfield 12%, register 17%, fuse 27%, qc 3%). `qc` is the
run's `qc` event (`status`, `n_flags`, `flags`, `report`). `error` is the
failed step's error, or the exit code and the last lines of the output when
the process died without one.
States: `queued` → `running` → `done` | `failed` | `cancelled`, and
`interrupted` for a run whose helper stopped while it ran (found again from
its work folder on the next start; resuming is a later feature).

### `GET /api/queue`, `POST /api/queue`

```json
{"mode": "manual", "paused": true, "queued": 2, "running": 0}
```

In `manual` mode (the default) the queue starts paused: runs posted to
`/api/runs` wait (`queued`) until `POST /api/queue {"paused": false}`. Then
they start in order, `max_runs` at a time, and the queue pauses again once
nothing is queued or running (runs added while it runs join it).
`{"paused": true}` starts no new runs; running ones finish. Runs queued again
after a restart of the helper wait for a start too. In `auto` mode runs start
as soon as they are queued, as before. `409` (`updating`) to start the queue
while the helper updates spimprep.

### `GET /api/runs/{id}/events?since=SEQ`

A stream of events as **NDJSON** (one JSON object per line, chunked), read
with `fetch` (EventSource can't send the token header). It starts with the
events after `since` (all of them when it's missing), then follows the run
until it finishes. On reconnect the site passes the last `seq` it saw.

```json
{"seq": 1, "t": "…", "type": "state", "state": "running"}
{"seq": 2, "t": "…", "type": "step", "step": "import", "status": "start"}
{"seq": 3, "t": "…", "type": "progress", "step": "import", "done": 12, "total": 188, "unit": "tiles"}
{"seq": 4, "t": "…", "type": "log", "level": "INFO", "message": "…"}
{"seq": 9, "t": "…", "type": "step", "step": "import", "status": "end", "seconds": 1920}
{"seq": 99, "t": "…", "type": "qc", "status": "pass", "n_flags": 0}
{"seq": 100, "t": "…", "type": "state", "state": "done"}
```

In the spike the first event reached the page 40 ms after the request, so
events arrive as they are written, not when the stream ends.

`state` and `note` events come from the helper; the rest from `spimprep run
--events`, whose own last event is `state` `done` or `failed`. The helper adds
a `state` event only when that's not already the last one (`cancelled`,
`interrupted`, or `failed` for a process that died without saying why).

### `POST /api/runs/{id}/cancel`

`202` and the run goes to `cancelled` once the process has stopped (POSIX:
SIGTERM to its process group, then SIGKILL after 30 s; Windows:
CTRL_BREAK_EVENT to its process group, then `taskkill /T /F`, which also ends
pool workers). `409` if it already finished. A queued run is just removed
from the queue (state `cancelled`).

### `GET /api/runs/{id}/qc`, `GET /api/runs/{id}/report`

`qc/summary.json` of the run, and the QC HTML report. The site fetches the
report with the token and shows it from a blob URL, so no token goes into a
URL.

### `GET /api/update`, `POST /api/update`

`GET` looks up the latest release on PyPI (as `spimprep update --dry-run`):

```json
{"installed": "0.1.0", "latest": "0.2.0", "update_available": true,
 "install": "uv-tool", "pinned": false, "gpu": false,
 "command": ["uv", "tool", "upgrade", "spimprep-core"],
 "command_line": "uv tool upgrade spimprep-core",
 "instructions": null, "replace_after_exit": false}
```

`latest` is `null` when PyPI can't be reached. `command` is `null` when
there's nothing to run: up to date, or a container or source install
(`instructions` then says what to do). The site shows the badge from
`/api/version`'s cached `latest_version` and calls `GET /api/update` only
when asked, since it contacts PyPI.

`POST` (empty body) → `202` `{"state": "running", "version": "0.2.0",
"command": [...], "message": "..."}`, then:

- Linux, macOS and pip installs: the command runs in the helper; its output
  goes to the helper's terminal and to `update.log` in the state folder. When
  it succeeds the helper exits (about 2 s later, so the site can see it) with
  "updated to 0.2.0. Start it again with: spimprep serve". When it fails the
  helper keeps running and accepts runs again.
- Windows with `uv tool`: the files of the running helper can't be replaced, so
  the command runs in a new console window once the helper has exited
  (`state` is `handed_off`).

While the update runs, `GET` has a `job` (`state` `running` | `done` |
`failed` | `handed_off`, `exit_code`, `error`, the last 4 kB of the `log`),
and new runs and a second update get `409` `updating`. Refusals: `409`
`runs_active` (with `active_runs`) while runs are queued or running, `409`
`up_to_date`, `503` `offline`, `422` `cannot_update` (container or source
install, with `instructions`), `422` `no_uv` (`uv` not on `PATH`). After a
successful update the site asks the user to start `spimprep serve` again and
open the link it prints (every start has a new token).

## Changes needed in the pipeline

- **Progress events**: `spimprep run --events FILE` writes the NDJSON events
  above (step start/end, per-tile import, per-block fusion, QC result). The
  helper tails that file and gives every line a `seq`. This is also useful
  without the helper (scripts, the drop-folder automation in #84).
- **Run records**: the helper keeps one folder per run in the user's state
  folder (`$XDG_STATE_HOME/spimprep/runs/<id>/`, default
  `~/.local/state/spimprep/runs/`; `~/Library/Application Support/spimprep/runs/`;
  `%LOCALAPPDATA%\spimprep\runs\`): `run.json` (request, command, pid and
  the process's start time, work folder, state), `events.ndjson` and
  `output.log`. On start:
  - runs that were `running` but whose process is gone become `interrupted`
    (not restarted automatically), unless their events say they finished;
    a run whose process still runs (the helper crashed) is followed again;
  - runs still `queued` are **queued again**, in their old order, with a note
    event (`{"type": "note", "message": "queued again after the helper
    restarted at …"}`) that the runs panel shows.
- Runs execute as `spimprep run …` subprocesses (not in the helper process),
  one at a time by default (`--max-runs`).

## Changes in the site

- Connection: read the fragment, `GET /api/version`, check `api_version`,
  show helper status in the header; a clear message when local network access
  is denied.
- A `ByteSource` over `fetch` + `Range` for `/files`, so the raw-tiles page
  and the OME-Zarr reader work on helper paths as they do on dropped files.
- Raw-tiles page: a folder browser (`/api/fs`) besides drag-and-drop, and a
  **Stitch** button (`POST /api/runs`) instead of only the command.
- A runs panel: queue, progress, log, QC, "open result" (OME-Zarr through
  `/files`).
- Tests against a fake helper in CI; an end-to-end test with the real
  `spimprep serve` on the small test acquisition.

## Decisions (2026-12)

1. File access is unrestricted by default; `--root` / `roots:` restricts it.
2. A config file (system-wide, then per user) for port, allowlist, roots and
   run limit; flags override it.
3. Queued runs are queued again after a restart, with a note; interrupted runs
   are not restarted automatically.
4. Safari is not a requirement (stitching runs on Windows and Linux). Chrome,
   Firefox (both tried) and Edge (Chromium) need the one-time local network
   access permission. No fallback of serving the site from the helper is
   planned.
5. One helper per user; several users can share a workstation, each with their
   own helper, config, state and token.
