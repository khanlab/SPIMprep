// Headless Chromium against helper_spike.py: a page on the public site (and on a
// site not on the allowlist) calls the helper on 127.0.0.1.
//   NODE_PATH=<dir with playwright-core> node helper_spike_browser.cjs PORT TOKEN TILE_FILE
const { chromium } = require("playwright-core");
const [port, token, tile] = process.argv.slice(2);

// runs inside the page
async function probe({ port, token, tile, host }) {
  const base = `http://${host}:${port}`;
  const auth = { Authorization: `Bearer ${token}` };
  const out = {};
  const tryit = async (name, fn) => {
    const t0 = performance.now();
    try {
      out[name] = { ok: true, value: await fn(), ms: Math.round(performance.now() - t0) };
    } catch (e) {
      out[name] = { ok: false, error: String(e), ms: Math.round(performance.now() - t0) };
    }
  };
  await tryit("version", async () => (await fetch(`${base}/api/version`, { headers: auth })).json());
  await tryit("no token", async () => {
    const r = await fetch(`${base}/api/version`);
    return `${r.status} ${JSON.stringify(await r.json())}`;
  });
  await tryit("fs", async () => {
    const j = await (await fetch(`${base}/api/fs?path=${encodeURIComponent(tile.replace(/\/[^/]*$/, ""))}`, { headers: auth })).json();
    return `${j.entries.length} entries`;
  });
  await tryit("range 1.1 MB x20", async () => {
    const plane = 2560 * 224 * 2;
    const url = `${base}/files${tile.split("/").map(encodeURIComponent).join("/")}`;
    let bytes = 0;
    const t0 = performance.now();
    for (let k = 0; k < 20; k++) {
      const start = 8 + k * 4 * 1147072;
      const r = await fetch(url, { headers: { ...auth, Range: `bytes=${start}-${start + plane - 1}` } });
      if (r.status !== 206) throw new Error(`status ${r.status}`);
      bytes += (await r.arrayBuffer()).byteLength;
    }
    return `${(bytes / 1e6 / ((performance.now() - t0) / 1000)).toFixed(0)} MB/s`;
  });
  await tryit("run + events", async () => {
    const r = await fetch(`${base}/api/runs`, { method: "POST", headers: { ...auth, "Content-Type": "application/json" }, body: JSON.stringify({ input: "/x", output: "/y" }) });
    const { id } = await r.json();
    const ev = await fetch(`${base}/api/runs/${id}/events`, { headers: auth });
    const reader = ev.body.pipeThrough(new TextDecoderStream()).getReader();
    let text = "";
    let firstAt = null;
    const t0 = performance.now();
    for (;;) {
      const { value, done } = await reader.read();
      if (done) break;
      if (firstAt === null) firstAt = performance.now() - t0;
      text += value;
    }
    const lines = text.trim().split("\n").map((l) => JSON.parse(l));
    return `${lines.length} events, first after ${Math.round(firstAt)} ms (streamed, not buffered), last ${lines.at(-1).state}`;
  });
  return out;
}

(async () => {
  const browser = await chromium.launch();
  console.log("chromium", browser.version());
  const scenarios = [
    { name: "public site (khanlab.ca), 127.0.0.1, no permission granted", url: "https://www.khanlab.ca/mind-spim-qc/", host: "127.0.0.1" },
    { name: "public site, 127.0.0.1, local-network-access granted", url: "https://www.khanlab.ca/mind-spim-qc/", host: "127.0.0.1", grant: true },
    { name: "public site, localhost, local-network-access granted", url: "https://www.khanlab.ca/mind-spim-qc/", host: "localhost", grant: true },
    { name: "site NOT on the allowlist (example.com), permission granted", url: "https://example.com/", host: "127.0.0.1", grant: true },
  ];
  for (const s of scenarios) {
    const context = await browser.newContext();
    if (s.grant) {
      try {
        await context.grantPermissions(["local-network-access"], { origin: new URL(s.url).origin });
      } catch (e) {
        console.log("  (grantPermissions failed:", e.message.split("\n")[0], ")");
      }
    }
    const page = await context.newPage();
    const msgs = [];
    page.on("console", (m) => msgs.push(m.text()));
    await page.goto(s.url);
    const result = await page.evaluate(probe, { port, token, tile, host: s.host });
    console.log(`\n== ${s.name}`);
    for (const [k, v] of Object.entries(result)) console.log(`  ${k}: ${v.ok ? "OK" : "FAIL"} ${v.ms} ms  ${v.ok ? JSON.stringify(v.value).slice(0, 140) : v.error}`);
    for (const m of msgs.slice(0, 3)) console.log("  console:", m.slice(0, 200));
    await context.close();
  }
  await browser.close();
})();
