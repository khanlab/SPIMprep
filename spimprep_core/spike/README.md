# Spike: a public web page talking to a helper on 127.0.0.1

Question: can the SPIM QC site (https://www.khanlab.ca, GitHub Pages) call a
`spimprep serve` helper on the user's own computer, and do the planned
protections work? See [the API draft](../docs/helper-api.md).

- `helper_spike.py`: standard-library server with a fake subset of the API
  (`/api/version`, `/api/fs`, `/files` with ranges, `POST /api/runs`, an NDJSON
  event stream) and the planned checks (loopback bind, Host header, Origin
  allowlist, bearer token, CORS/PNA preflight).
- `helper_spike_browser.cjs`: headless Chromium (Playwright) loads the live
  site, so requests come from the real public origin, and calls the helper
  from the page.

```
python helper_spike.py --port 8765 --token spiketoken
NODE_PATH=<node_modules with playwright-core> node helper_spike_browser.cjs 8765 spiketoken <a Blaze .ome.tif>
```

## Results (2026-12-11, Chromium 159, Linux)

| Page | Helper host | Local network access | Result |
|---|---|---|---|
| www.khanlab.ca | 127.0.0.1 | not granted | blocked by the browser before any request reaches the helper (`TypeError: Failed to fetch`; console: "Permission was denied for this request to access the `loopback` address space") |
| www.khanlab.ca | 127.0.0.1 | granted | all calls work |
| www.khanlab.ca | localhost | granted | all calls work |
| example.com (not allowed) | 127.0.0.1 | granted | blocked: preflight 403, and the simple GET without preflight rejected by the server's Origin check (403) |

With the permission granted:

- `GET /api/version`: about 50 ms, including the CORS preflight.
- Wrong or missing token: 401, and the page can read the JSON error (CORS
  headers are sent on errors too).
- `/files` with `Range`: 20 reads of a 1.1 MB plane at 103–114 MB/s (local
  disk, file in cache).
- Run + events: `fetch` streams NDJSON as it arrives (first event after
  40 ms; 16 events over 0.8 s).
- Chromium sent no `Access-Control-Request-Private-Network` header: the
  current mechanism is the permission, not the older preflight header.
  Answering the header anyway is harmless.

Server-side checks with curl:

| Request | Result |
|---|---|
| `Host: evil.example` (DNS rebinding) with the token | 403 |
| `Origin: https://evil.example`, simple GET, with the token | 403 |
| no Origin (curl, scripts), with the token | 200 |
| wrong token | 401 |
| preflight from a non-allowed origin | 403 |
| listening socket | 127.0.0.1:8765 only |

## Firefox (2026-12-11, Linux desktop, by hand with `console-test.js`)

Firefox also has a **local network access** permission. It prompted once; after
it was granted, each request was logged as allowed (`prompt action:
auto_allow`) and reached the helper:

| Call | Result |
|---|---|
| version | OK, 15 ms |
| no token | 401 as expected, 7 ms |
| folder listing | OK, 34 ms |
| run + events | OK, 16 events streamed over 0.8 s |

## Conclusions

- The site can stay on GitHub Pages; no server-side change is needed.
- In Chrome/Edge and Firefox the user has to allow **local network access**
  once per site (a permission prompt). The site has to detect the `TypeError` and explain
  it. In headless tests the permission is granted with
  `context.grantPermissions(["local-network-access"])`.
- Server-side Origin checks are required, not just CORS: simple GETs reach the
  server without a preflight.
- `fetch` streaming works for events, so no EventSource (which can't send the
  token header) and no token in URLs.

## Not tried yet

- **Safari** (macOS): not a requirement (stitching runs on Windows and
  Linux), so not tried. To try it anyway: start `helper_spike.py`, open
  https://www.khanlab.ca/mind-spim-qc/, open the developer console and paste
  `console-test.js` (it prints one line per call).
- Real Chrome/Edge on Windows: the wording of the permission prompt, and
  whether the choice is remembered (also not checked for Firefox yet).
