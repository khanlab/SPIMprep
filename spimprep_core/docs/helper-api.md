# `spimprep serve`: local helper API (draft, version 1)

Status: **draft for review**, nothing implemented yet. The browser findings
come from the spike in [`spike/`](../spike/README.md).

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
               [--max-runs 1] [--open]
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

**Remote computers** (a workstation, a cluster node): run the helper there
and forward the port, e.g. `ssh -L 8765:127.0.0.1:8765 workstation`. To
the browser it is still 127.0.0.1, so nothing else changes.

## Security

The helper can read the user's files and run spimprep, so every request is
checked:

1. **Loopback only**: bound to 127.0.0.1, never 0.0.0.0.
2. **Host header** must be `127.0.0.1`, `localhost` or `[::1]` (with the
   port). This blocks DNS rebinding, where a hostile site points its own name
   at 127.0.0.1.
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
7. **Files**: read-only. With `--root DIR` (repeatable), `/api/fs` and
   `/files` only reach paths under those folders (after resolving symlinks).
   Without it, whatever the user can read (it is their own computer, behind
   the token).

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
  "max_runs": 1
}
```

`latest_version` comes from the cached update check (may be `null`). `gpus`
comes from `nvidia-smi` (no CUDA in the helper). `roots` is `null` when not
restricted.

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
  "free_bytes": 3100000000000,
  "entries": [
    {"name": "brain1", "kind": "dir", "mtime": "…", "blaze": true},
    {"name": "notes.txt", "kind": "file", "size": 120, "mtime": "…"}
  ]
}
```

`blaze` is `true` for folders that contain Blaze tile files (checked by name,
cheap), so the browser can mark acquisitions.

### `POST /api/check`

Runs spimprep's own reader on a folder (the same code as `spimprep import`):
the definitive answer to "will spimprep accept this?".

Request: `{"input": "D:\\data\\brain1"}`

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
  "disk": {"work_bytes": 1.02e12, "output_bytes": 3.2e11, "free_bytes": 3.1e12}
}
```

The browser keeps doing its own pixel-level checks (montage, side views)
through `/files`.

### `GET /files/{path}` (and `HEAD`)

Read-only file access with `Range: bytes=a-b` → `206` with `Content-Range`.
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
- `work`: work folder (default: next to the output, as for `spimprep run`).
- `set`: any config keys (`--set key=value`), validated against the known
  config before the run is queued.

Returns `201`:

```json
{"id": "r-20261211-1427-3fa2", "state": "queued", "position": 0,
 "work": "D:\\data\\brain1_work", "command": ["spimprep", "run", "…"]}
```

`422` if the input fails the check, the output exists, or a key is unknown.

### `GET /api/runs`, `GET /api/runs/{id}`

```json
{
  "id": "r-20261211-1427-3fa2",
  "state": "running",
  "input": "…", "output": "…", "work": "…",
  "created": "…", "started": "…", "finished": null,
  "step": "fuse", "fraction": 0.41,
  "steps": {"import": {"seconds": 1920}, "flatfield": {"seconds": 534}},
  "qc": null,
  "error": null,
  "spimprep_version": "0.2.0"
}
```

States: `queued` → `running` → `done` | `failed` | `cancelled`, and
`interrupted` for a run whose helper stopped while it ran (found again from
its work folder on the next start; resuming is a later feature).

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

### `POST /api/runs/{id}/cancel`

`202` and the run goes to `cancelled` once the process has stopped (POSIX:
SIGTERM to its process group, then SIGKILL after 30 s; Windows:
CTRL_BREAK_EVENT, then terminate). `409` if it already finished. A queued run
is just removed from the queue.

### `GET /api/runs/{id}/qc`, `GET /api/runs/{id}/report`

`qc/summary.json` of the run, and the QC HTML report. The site fetches the
report with the token and shows it from a blob URL, so no token goes into a
URL.

### `GET /api/update`, `POST /api/update`

`GET`: `{"installed": "0.1.0", "latest": "0.2.0", "command": ["uv", "tool", "upgrade", "spimprep-core"]}`
(as `spimprep update --dry-run`). `POST` (`409` while runs are active):
updates, then the helper exits with a message to start it again (on Windows
it has to exit for the update to replace its files). The site then shows
"restart `spimprep serve`".

## Changes needed in the pipeline

- **Progress events**: `spimprep run --events FILE` writes the NDJSON events
  above (step start/end, per-tile import, per-block fusion, QC result). The
  helper tails that file and gives every line a `seq`. This is also useful
  without the helper (scripts, the drop-folder automation in #84).
- **Run records**: the helper keeps one JSON file per run in its state folder
  (`~/.local/state/spimprep/runs/`, `%LOCALAPPDATA%\spimprep\runs\`): request,
  command, pid, work folder. On start it marks runs whose process is gone as
  `interrupted`.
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

## Open questions

1. Default `--root`: unrestricted (simple), or home + drives only?
2. Should the helper remember the allowlist and port in a config file, or
   only take flags?
3. Run queue across restarts: re-queue `queued` runs on the next start, or
   drop them?
4. Safari: not tried yet (Firefox works with the permission) (see the spike notes). If either can't
   reach 127.0.0.1 from an https page, the fallback is the helper serving a
   copy of the site from its own origin.
5. One helper per computer, or per user? (Ports clash when two users share a
   workstation; the token keeps them apart, but the second gets another
   port.)
