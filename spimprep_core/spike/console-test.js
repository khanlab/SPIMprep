// Paste into the developer console of https://www.khanlab.ca/mind-spim-qc/ while
// `python helper_spike.py --port 8765 --token spiketoken` runs on the same computer.
// Prints one line per call: what this browser allows a public page to do with 127.0.0.1.
(async () => {
  const base = "http://127.0.0.1:8765";
  const auth = { Authorization: "Bearer spiketoken" };
  const report = (name, ok, detail) => console.log(`${ok ? "OK  " : "FAIL"} ${name}: ${detail}`);
  const step = async (name, fn) => {
    const t0 = performance.now();
    try {
      report(name, true, `${await fn()} (${Math.round(performance.now() - t0)} ms)`);
    } catch (e) {
      report(name, false, String(e));
    }
  };
  console.log(navigator.userAgent);
  await step("version", async () => JSON.stringify(await (await fetch(`${base}/api/version`, { headers: auth })).json()));
  await step("no token gives 401", async () => (await fetch(`${base}/api/version`)).status);
  await step("folder listing", async () => (await (await fetch(`${base}/api/fs`, { headers: auth })).json()).entries.length + " entries");
  await step("run events stream", async () => {
    const { id } = await (await fetch(`${base}/api/runs`, { method: "POST", headers: { ...auth, "Content-Type": "application/json" }, body: "{}" })).json();
    const reader = (await fetch(`${base}/api/runs/${id}/events`, { headers: auth })).body.pipeThrough(new TextDecoderStream()).getReader();
    let n = 0, first = null;
    const t0 = performance.now();
    for (;;) {
      const { value, done } = await reader.read();
      if (done) break;
      first ??= Math.round(performance.now() - t0);
      n += value.trim().split("\n").length;
    }
    return `${n} events, first after ${first} ms`;
  });
})();
