"""Poll a shared inbox for complete Blaze acquisitions (one directory per scan).

One lock per output name serializes pollers, Slurm workers and retries. The
worker keeps it throughout stitching. Only the hidden state directory and the
scratch disk are writable until an atomic rename publishes the result.
"""
from __future__ import annotations

import errno
import hashlib
import itertools
import json
import logging
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time
import uuid

import yaml

from . import config, events, provenance

log = logging.getLogger("spimprep")


def settings(path):
    raw = yaml.safe_load(path.read_text())
    for key in ("inbox", "output", "scratch"):
        raw[key] = (path.parent / raw[key]).resolve()
    roots = [raw[k] for k in ("inbox", "output", "scratch")]
    for a in roots:
        if sum(a.is_relative_to(b) for b in roots) != 1:
            raise ValueError("inbox, output and scratch must be separate directories")
    if not raw["inbox"].is_dir() or not raw["output"].is_dir():
        raise ValueError("mount or create the inbox and output directories first")
    raw.setdefault("formats", ["ome_zarr"])
    raw.setdefault("pipeline", {})
    raw.setdefault("backend", "local")
    raw.setdefault("poll_seconds", 30)
    raw.setdefault("stable_seconds", 300)
    for key in ("stable_seconds", "poll_seconds"):
        if not math.isfinite(raw[key]) or raw[key] <= 0:
            raise ValueError(f"{key} must be positive")
    if raw["backend"] not in ("local", "slurm"):
        raise ValueError("backend must be local or slurm")
    if not isinstance(raw.get("sbatch", []), list) or not all(
        isinstance(arg, str) and arg.startswith("-") for arg in raw.get("sbatch", [])
    ):
        raise ValueError("sbatch must list options such as --mem=32G")
    qc = raw["pipeline"].get("qc", {})
    if not qc.get("enabled", True) or not qc.get("report", True):
        raise ValueError("watch requires the QC checks and HTML report")
    if not raw["formats"] or set(raw["formats"]) - {"ome_zarr", "imaris"}:
        raise ValueError("formats must list ome_zarr and/or imaris")
    if not isinstance(raw["channels"], list) or not raw["channels"]:
        raise ValueError("supply a list of channel names")
    if raw.get("marker"):
        check_name(raw["marker"])
    return raw


def check_name(name):
    if not name or name.startswith((".", "-")) or Path(name).name != name:
        raise ValueError(f"invalid folder or marker name: {name!r}")


def save(path, data):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w") as f:
        json.dump(data, f, indent=2)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def record(folder, state, status, **fields):
    state.update(status=status, updated=provenance.now(), **fields)
    save(folder / "status.json", state)
    log.info("%s: %s %s", folder.name, status, fields.get("detail", ""))


def snapshot(src):
    """Include modification times so equal-size replacements reset the timer."""
    rows = []
    for p in sorted(src.iterdir()):
        if p.name == "measurementInfo.txt" or p.name.endswith(".ome.tif"):
            if p.is_symlink() or not p.is_file():
                raise ValueError(f"expected regular file: {p}")
            s = p.stat()
            rows.append((p.name, s.st_size, s.st_mtime_ns))
    return hashlib.sha256(json.dumps(rows).encode()).hexdigest(), sum(
        name.endswith(".ome.tif") for name, _, _ in rows
    )


def missing_stacks(src, channels):
    """Include missing rows or channels, even when none of their files exist."""
    from .io.blaze import ZSTACK_RE, read_measurement_info

    info = read_measurement_info(src)
    matches = [m for p in src.glob("*.ome.tif") if (m := ZSTACK_RE.match(p.name))]
    prefixes = {m["prefix"] for m in matches}
    if len(prefixes) != 1:
        return []  # Let read_blaze_layout explain unknown or multiple acquisitions.
    prefix = prefixes.pop()
    present = {(int(m["tilex"]), int(m["tiley"]), int(m["channel"])) for m in matches}
    # First index is the row (Y), second is the column (X), as in stage_xy.
    return [
        f"{prefix}_Blaze[{row:02d} x {col:02d}]_C{c:02d}.ome.tif"
        for row, col, c in itertools.product(
            range(info.y.steps), range(info.x.steps), range(len(channels))
        )
        if (row, col, c) not in present
    ]


def validate(src, channels):
    from .io.blaze import read_blaze_layout
    from .io.blaze_tif import BlazeTiff

    layout = read_blaze_layout(src, channels=channels)
    if list(map(int, layout.channel_ids)) != list(range(len(channels))):
        raise ValueError("expected contiguous channels starting at C00")
    if len(list(src.glob("*.ome.tif"))) != layout.n_tiles * layout.n_channels:
        raise ValueError("unexpected tile files")
    for tile in layout.tiles:
        for name in tile.files:
            try:
                t = BlazeTiff(str(src / name))
                if not t.fast:
                    # Require the last plane to be readable on the fallback path.
                    t.read(t.nz - 1, t.nz)
            except Exception as exc:
                raise ValueError(f"cannot read complete stack: {name}") from exc
            if list(t.shape) != layout.shape_zyx:
                raise ValueError(f"unexpected stack dimensions: {name}")
    return layout


def notify(cfg, folder, state):
    result = cfg["output"] / folder.name
    link = (result / "QC.html") if state["status"] == "done" else folder / "status.json"
    message = f"{folder.name}: {state['status']} · {state.get('detail', '')} · {link.as_uri()}"
    save(folder / "notification.json", {"text": message})
    if key := cfg.get("webhook_env"):
        import urllib.request

        try:
            req = urllib.request.Request(
                os.environ[key], data=json.dumps({"text": message}).encode(),
                headers={"Content-Type": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=10):
                pass
        except Exception as exc:
            # Never log a webhook URL or turn a delivery error into a new job.
            log.warning("notification failed (%s), saved locally", type(exc).__name__)


def check_space(src, scratch, cfg, params, layout, completed):
    """Use the helper's estimates on the worker, where scratch is mounted."""
    from .serve.check import estimate
    from .steps.import_tiles import import_mode

    scratch.mkdir(parents=True, exist_ok=True)
    if "fuse" in completed:
        # An interrupted staging copy may already occupy most of this space.
        # Let rsync verify and finish it without budgeting a second full copy.
        return
    formats = cfg["formats"]
    # Imaris-only fusion also builds a temporary Zarr on scratch.
    local_formats = list(dict.fromkeys(["ome_zarr", *formats]))
    sizes = estimate(
        layout, local_formats,
        direct="import" in completed or import_mode(params, src) == "direct",
        write_corrected="flatfield" not in completed and params["flatfield"]["write_corrected"],
    )
    local = sizes["work_bytes"] + sizes["output_bytes"]
    output = cfg["output"]
    shared = estimate(layout, formats)["output_bytes"]
    needs = [(scratch, local), (output, shared)]
    if scratch.stat().st_dev == output.stat().st_dev:
        needs = [(scratch, local + shared)]
    for path, needed in needs:
        free = shutil.disk_usage(path).free
        if free < needed:
            raise OSError(
                errno.ENOSPC,
                f"estimated {needed / 1e9:.2f} GB needed, {free / 1e9:.2f} GB free",
                str(path),
            )


def stitch(src, scratch, cfg, folder, state, layout):
    from . import pipeline

    work = scratch / "work"
    product = scratch / "result"
    params = config.deep_merge(config.defaults(), cfg["pipeline"])
    params["import"]["channels"] = cfg["channels"]
    checkpoint = scratch / "steps.json"
    completed = json.loads(checkpoint.read_text()) if checkpoint.exists() else {}
    check_space(src, scratch, cfg, params, layout, completed)
    product.mkdir(exist_ok=True)
    out = product / "image"
    report = product / "QC.html"

    def before_step(name, timings):
        save(checkpoint, timings)
        record(folder, state, "running", detail=name, timings=timings)

    times = pipeline.run_all(
        src, out, params, work=work, formats=cfg["formats"],
        completed=completed, before_step=before_step,
    )
    save(checkpoint, times)
    generated = pipeline.default_report_path(out)
    if generated.is_file():
        generated.replace(report)
    for output in [*pipeline.output_paths(out, cfg["formats"]).values(), report]:
        if not output.exists():
            raise FileNotFoundError(output)
    summary = json.loads((work / "qc/summary.json").read_text())
    state.update(qc=summary["status"], timings=times)
    return product


# Retry an interrupted transfer in this job while we still own the lock and
# have the finished image on this node. Never retry the computation here.
COPY_DELAYS = (30, 60)
RETRY_ERRNOS = {
    "EIO", "ESTALE", "ETIMEDOUT", "ECONNRESET", "ENETDOWN", "ENETUNREACH", "EHOSTUNREACH",
}


def publish(product, folder, dest, state, src):
    stage = folder / "publishing"
    for attempt in range(len(COPY_DELAYS) + 1):
        try:
            if dest.exists() or dest.is_symlink():
                raise FileExistsError(dest)
            if stage.is_symlink():
                raise ValueError(f"expected a private staging directory: {stage}")
            stage.mkdir(exist_ok=True)
            (stage / "COMPLETE").unlink(missing_ok=True)
            # Checksums let rsync reuse complete files in the private staging area.
            subprocess.run(
                ["rsync", "-rltc", "--delete", f"{product}/", f"{stage}/"], check=True
            )
            if snapshot(src)[0] != state["input"]:
                raise ValueError("source changed while publishing")
            if dest.exists() or dest.is_symlink():
                raise FileExistsError(dest)
            completed = dict(state, status="done", detail=f"QC {state['qc']}",
                             finished=provenance.now(), copy_attempts=attempt + 1)
            save(stage / "COMPLETE", completed)
            stage.rename(dest)
            state.update(completed)
            return
        except subprocess.CalledProcessError as exc:
            # rsync socket, file or protocol I/O, partial transfer and timeouts.
            if exc.returncode not in (10, 11, 12, 23, 30, 35) or attempt == len(COPY_DELAYS):
                raise
        except OSError as exc:
            if errno.errorcode.get(exc.errno) not in RETRY_ERRNOS or attempt == len(COPY_DELAYS):
                raise
        delay = COPY_DELAYS[attempt]
        log.warning("%s: copy interrupted, retrying in %ds", folder.name, delay)
        time.sleep(delay)


def submit(path, src, cfg, folder, state):
    token = uuid.uuid4().hex
    record(folder, state, "submitting", detail="awaiting sbatch receipt", token=token)
    command = [
        sys.executable, "-m", "spimprep_core.cli", "watch", str(path),
        "--job", src.name, token,
    ]
    script = "#!/bin/sh\nexec " + shlex.join(command) + "\n"
    receipt = subprocess.run(
        ["sbatch", *cfg.get("sbatch", []), "--parsable",
         "--job-name=spim-" + token, "--output=" + str(folder / "slurm-%j.log")],
        input=script, capture_output=True, text=True, check=True,
    )
    job_id = receipt.stdout.strip().split(";")[0]
    if not job_id.isdigit():
        # sbatch returned success. Only the job with this token may proceed.
        # Do not turn a lost receipt into a second submission.
        record(folder, state, "submitting", detail=f"check Slurm for spim-{token}")
        log.error("no job ID returned for spim-%s", token)
        return
    record(folder, state, "queued", job_id=job_id, detail=f"Slurm {job_id}")


def check_inputs(cfg, src, folder, state, token):
    version = provenance.version_string()
    recipe = json.dumps(
        [str(src), cfg["channels"], cfg["formats"], cfg["pipeline"], version], sort_keys=True
    )
    recipe = hashlib.sha256(recipe.encode()).hexdigest()
    if src.is_symlink() or not src.is_dir():
        raise ValueError(f"acquisition directory unavailable: {src.name}")
    fingerprint, count = snapshot(src)
    same = state.get("input") == fingerprint and state.get("recipe") == recipe
    if token and not same:
        raise ValueError("input or configuration changed after submission")
    marker = cfg.get("marker")
    if not same:
        state.clear()
        state.update(input=fingerprint, recipe=recipe, since=time.time(),
                     version=version, run_id=uuid.uuid4().hex)
        record(folder, state, "waiting", detail=f"observed {count} stacks")
    if marker:
        if not (src / marker).is_file() or (src / marker).is_symlink():
            if token:
                raise ValueError("completion marker missing after submission")
            if state.get("detail") != f"waiting for {marker}":
                record(folder, state, "waiting", detail=f"waiting for {marker}")
            return
    elif not token and time.time() - state["since"] < cfg["stable_seconds"]:
        return
    missing = []
    try:
        missing = missing_stacks(src, cfg["channels"])
        if missing:
            raise ValueError(f"missing {missing[0]} ({len(missing)} missing in total)")
        layout = validate(src, cfg["channels"])
        if snapshot(src)[0] != fingerprint:
            raise ValueError("files changed during checks")
    except Exception as exc:
        if token:
            raise
        if str(exc) != state.get("detail"):
            record(folder, state, "waiting", detail=str(exc), missing_files=missing)
        return

    return layout, fingerprint


def failed_jobs(root, sources):
    """One accounting query per poll, including jobs cancelled before startup."""
    ids = set()
    for src in sources:
        path = root / src.name / "status.json"
        if src.name.startswith(".") or path.parent.is_symlink():
            continue
        try:
            state = json.loads(path.read_text())
        except (OSError, ValueError):
            # New scan, or a problem to handle under its own lock in process().
            continue
        if state.get("status") == "queued":
            ids.add(state["job_id"])
    if not ids:
        return {}
    try:
        result = subprocess.run(
            ["sacct", "-X", "-n", "-j", ",".join(sorted(ids)), "-o", "JobIDRaw,State", "-P"],
            text=True, capture_output=True, check=True, timeout=20,
        )
    except (OSError, subprocess.SubprocessError):
        log.warning("Slurm accounting unavailable, leaving queued jobs alone")
        return {}
    failed = {}
    for line in result.stdout.splitlines():
        job, _, status = line.partition("|")
        outcome = status.strip().partition(" ")[0]
        if outcome in {"CANCELLED", "FAILED", "TIMEOUT", "NODE_FAIL", "OUT_OF_MEMORY", "BOOT_FAIL"}:
            failed[job] = outcome
    return failed


def process(path, cfg, src, folder, retry, token, failures):
    dest = cfg["output"] / src.name
    status = folder / "status.json"
    state = json.loads(status.read_text()) if status.exists() else {}
    if dest.is_symlink():
        raise FileExistsError(dest)
    if dest.exists():
        if not (dest / "COMPLETE").is_file():
            raise FileExistsError(f"refusing to overwrite {dest}")
        if state.get("status") != "done":
            state = json.loads((dest / "COMPLETE").read_text())
            record(folder, state, "done", detail="recovered published result")
            notify(cfg, folder, state)
        return
    previous = state.get("status")
    if token:
        if previous not in ("queued", "submitting") or token != state.get("token"):
            raise ValueError("job is stale or was already started")
    elif previous in ("queued", "submitting"):
        job_id = state.get("job_id")
        if previous == "submitting" or job_id not in failures:
            return
        record(folder, state, "failed", detail=f"Slurm {job_id}: {failures[job_id]}")
        notify(cfg, folder, state)
        if not retry:
            return
    elif previous == "running" and not retry:
        # Acquiring the lock proves the previous worker no longer owns it.
        record(folder, state, "failed", detail="interrupted; use --retry")
        notify(cfg, folder, state)
        return
    elif previous in ("failed", "done") and not retry:
        return
    try:
        ready = check_inputs(cfg, src, folder, state, token)
        if not ready:
            return
        layout, fingerprint = ready
        if cfg["backend"] == "slurm" and not token:
            submit(path, src, cfg, folder, state)
            return
        job = os.environ.get("SLURM_JOB_ID") if token else f"local-{os.getpid()}"
        record(folder, state, "running", job_id=job, started=provenance.now(),
               detail=f"{layout.n_tiles * layout.n_channels} stacks ready")
        scratch = cfg["scratch"] / uuid.UUID(state["run_id"]).hex
        if scratch.is_symlink():
            raise ValueError(f"expected a private scratch directory: {scratch}")
        with events.session(folder / "events.ndjson"):
            product = stitch(src, scratch, cfg, folder, state, layout)
            if snapshot(src)[0] != fingerprint:
                raise ValueError("source changed while processing")
            record(folder, state, "running", detail="publishing")
            publish(product, folder, dest, state, src)
    except (Exception, KeyboardInterrupt) as exc:
        record(folder, state, "failed", detail=str(exc) or "interrupted")
        notify(cfg, folder, state)
        raise
    record(folder, state, "done", detail=state["detail"])
    notify(cfg, folder, state)
    if not cfg.get("keep_scratch", False):
        shutil.rmtree(scratch)


def run(args):
    if os.name != "posix":
        raise ValueError("watch needs Linux or macOS with shared file locks")
    import fcntl

    path = Path(args.settings).resolve()
    cfg = settings(path)
    selected, token = args.job or (args.retry, None)
    if selected:
        check_name(selected)
    while True:
        failed = False
        inbox = cfg["inbox"]
        root = cfg["output"] / ".spimprep"
        if root.is_symlink():
            raise ValueError(f"expected a private state directory: {root}")
        # Never create the output mount point if the share disappears.
        root.mkdir(exist_ok=True)
        sources = [inbox / selected] if selected else sorted(inbox.iterdir())
        failures = failed_jobs(root, sources) if cfg["backend"] == "slurm" and not token else {}
        for src in sources:
            if not token and (src.name.startswith((".", "-")) or src.is_symlink() or not src.is_dir()):
                if selected:
                    raise ValueError("unknown acquisition")
                continue
            try:
                folder = root / src.name
                if folder.is_symlink():
                    raise ValueError(f"expected a private state directory: {folder}")
                folder.mkdir(exist_ok=True)
                with (folder / "lock").open("a") as lock:
                    try:
                        fcntl.flock(lock, fcntl.LOCK_EX | (0 if token else fcntl.LOCK_NB))
                    except BlockingIOError:
                        log.info("%s: already locked", src.name)
                        continue
                    process(path, cfg, src, folder, args.retry, token, failures)
            except Exception:
                failed = True
                log.exception("%s: watch failed", src.name)
        if args.once or selected:
            return int(failed)
        time.sleep(cfg["poll_seconds"])
