"""Run a list of fusion configurations on a benchmark input and collect results.

usage: sweep.py INPUT_DIR CONFIGS_JSON RESULTS_CSV [--workdir /tmp/fusebench] [--only NAME ...]

INPUT_DIR: from crop_inputs.py (flatcorr.zarr, SPIM.json, affines.npz); copied to
--workdir first if it is not already there. CONFIGS_JSON: list of
{"name", "backend": "cupy"|"numpy", "n_workers", "out_chunks": [z,y,x],
 "in_chunks": [z,y,x] or null, "pool": "processes"}.
Each config runs in a fresh process under /usr/bin/time; its output is compared
with the first config's output (max abs difference on sampled chunks) and
deleted afterwards (the first one is kept as reference until the end).
"""

import argparse
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np
import zarr

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "..", "workflow", "scripts", "mvstitcher_fusion.py")


def rechunk(src_path, dst_path, chunks):
    src = zarr.open_array(src_path, mode="r")
    dst = zarr.open_array(
        dst_path,
        mode="w",
        shape=src.shape,
        chunks=(1, 1) + tuple(chunks),
        dtype=src.dtype,
        zarr_format=src.metadata.zarr_format,
    )
    for t in range(src.shape[0]):
        dst[t] = src[t]
    return dst_path


def level0(path):
    g = zarr.open_group(path, mode="r")
    return g["0"]


def compare(ref_path, path, n=24, seed=0):
    a, b = level0(ref_path), level0(path)
    if a.shape != b.shape:
        return f"shape {a.shape} vs {b.shape}"
    rng = np.random.default_rng(seed)
    maxdiff = 0
    for _ in range(n):
        sl = tuple(
            slice(o, o + w)
            for o, w in (
                (int(rng.integers(0, max(1, s - 128))), min(128, s))
                for s in a.shape[-3:]
            )
        )
        idx = (0,) * (a.ndim - 3) + sl
        maxdiff = max(
            maxdiff, int(np.abs(a[idx].astype(int) - b[idx].astype(int)).max())
        )
    return maxdiff


def parse_time(stderr):
    out = {}
    for key, pat in (
        ("max_rss_gb", r"Maximum resident set size \(kbytes\): (\d+)"),
        ("cpu_percent", r"Percent of CPU this job got: (\d+)%"),
        ("wall_clock", r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)"),
    ):
        m = re.search(pat, stderr)
        if m:
            out[key] = m.group(1)
    if "max_rss_gb" in out:
        out["max_rss_gb"] = round(int(out["max_rss_gb"]) / 1e6, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input_dir")
    ap.add_argument("configs")
    ap.add_argument("results")
    ap.add_argument("--workdir", default="/tmp/fusebench")
    ap.add_argument("--only", nargs="*")
    ap.add_argument(
        "--keep-ref", help="copy the reference (first) output here at the end"
    )
    ap.add_argument(
        "--full-graph",
        nargs=2,
        type=int,
        metavar=("NZ_TOTAL", "N_CHANNELS"),
        help="fuse from an input with the full tile shape (NZ_TOTAL planes, "
        "N_CHANNELS channels) in which only the slab's chunks exist, so that "
        "task graphs (and dispatch costs) are those of a whole-brain run; the "
        "output is cropped to the slab",
    )
    a = ap.parse_args()

    os.makedirs(a.workdir, exist_ok=True)
    local_in = os.path.join(a.workdir, "input")
    if os.path.abspath(a.input_dir) != os.path.abspath(local_in):
        t = time.time()
        if not os.path.exists(os.path.join(local_in, "affines.npz")):
            shutil.copytree(a.input_dir, local_in, dirs_exist_ok=True)
        print(f"staged input in {time.time() - t:.0f}s", flush=True)
    src_zarr = os.path.join(local_in, "flatcorr.zarr")
    src_chunks = list(zarr.open_array(src_zarr, mode="r").chunks[-3:])

    crop = None
    if a.full_graph:
        nz_total, n_ch = a.full_graph
        md = json.load(open(os.path.join(local_in, "SPIM.json")))
        z0 = md["benchmark_crop"]["z0"]
        src = zarr.open_array(src_zarr, mode="r")
        nz = src.shape[2]
        full_dir = os.path.join(a.workdir, f"input_full_{nz_total}_{n_ch}")
        full_zarr = os.path.join(full_dir, "flatcorr.zarr")
        if not os.path.exists(os.path.join(full_dir, "SPIM.json")):
            t = time.time()
            os.makedirs(full_dir, exist_ok=True)
            dst = zarr.open_array(
                full_zarr,
                mode="w",
                shape=(src.shape[0], n_ch, nz_total) + src.shape[3:],
                chunks=src.chunks,
                dtype=src.dtype,
                fill_value=0,
                zarr_format=src.metadata.zarr_format,
            )
            for ti in range(src.shape[0]):
                slab = src[ti, 0]
                for c in range(n_ch):
                    dst[ti, c, z0 : z0 + nz] = slab
            vz = float(md["physical_size_z"])
            for k in md["lookup_tile_offset_z"]:  # undo the crop shift
                md["lookup_tile_offset_z"][k] += z0 * vz
            json.dump(md, open(os.path.join(full_dir, "SPIM.json"), "w"))
            shutil.copy(os.path.join(local_in, "affines.npz"), full_dir)
            print(f"built full-graph input in {time.time() - t:.0f}s", flush=True)
        local_in, src_zarr = full_dir, full_zarr
        src_chunks = list(zarr.open_array(src_zarr, mode="r").chunks[-3:])
        crop = [z0, nz]

    configs = json.load(open(a.configs))
    if a.only:
        configs = [c for c in configs if c["name"] in a.only]
    fields = [
        "name",
        "backend",
        "n_workers",
        "pool",
        "dispatch",
        "in_chunks",
        "out_chunks",
        "seconds",
        "mvox_per_s",
        "gpu_util_mean",
        "gpu_util_max",
        "gpu_mem_max_mib",
        "max_rss_gb",
        "cpu_percent",
        "wall_clock",
        "n_blocks",
        "batch_s_median",
        "max_abs_diff_vs_ref",
        "host",
        "error",
    ]
    new = not os.path.exists(a.results)
    fp = open(a.results, "a", newline="")
    w = csv.DictWriter(fp, fieldnames=fields)
    if new:
        w.writeheader()
    ref = None
    for cfg in configs:
        in_chunks = cfg.get("in_chunks") or src_chunks
        in_zarr = src_zarr
        if list(in_chunks) != src_chunks:
            in_zarr = os.path.join(a.workdir, "in_{}_{}_{}.zarr".format(*in_chunks))
            if not os.path.exists(in_zarr):
                t = time.time()
                rechunk(src_zarr, in_zarr, in_chunks)
                print(
                    f"rechunked input to {in_chunks} in {time.time() - t:.0f}s",
                    flush=True,
                )
        out = os.path.join(a.workdir, f"out_{cfg['name']}.ome.zarr")
        stats = os.path.join(a.workdir, f"stats_{cfg['name']}.json")
        shutil.rmtree(out, ignore_errors=True)
        if crop:
            cfg = dict(
                cfg,
                crop_z=crop,
                channel_names=[f"c{i}" for i in range(a.full_graph[1])],
            )
        print(f"== {cfg['name']}: {cfg}", flush=True)
        p = subprocess.run(
            [
                "/usr/bin/time",
                "-v",
                sys.executable,
                os.path.join(HERE, "run_fusion_config.py"),
                SCRIPT,
                local_in,
                in_zarr,
                out,
                stats,
                json.dumps(cfg),
            ],
            capture_output=True,
            text=True,
        )
        row = {
            "name": cfg["name"],
            "backend": cfg["backend"],
            "n_workers": cfg["n_workers"],
            "pool": cfg.get("pool", "processes"),
            "dispatch": cfg.get("dispatch", "initializer"),
            "in_chunks": "x".join(map(str, in_chunks)),
            "out_chunks": "x".join(map(str, cfg["out_chunks"])),
        }
        row.update(parse_time(p.stderr))
        if p.returncode != 0 or not os.path.exists(stats):
            log_path = os.path.join(
                os.path.dirname(os.path.abspath(a.results)), f"log_{cfg['name']}.txt"
            )
            with open(log_path, "w") as lf:
                lf.write(p.stdout + "\n---- stderr ----\n" + p.stderr)
            errs = [ln for ln in p.stderr.splitlines() if "Error" in ln]
            row["error"] = (errs[-1] if errs else "see " + log_path)[:200]
        else:
            s = json.load(open(stats))
            row.update(
                seconds=s["seconds"],
                mvox_per_s=s["mvox_per_s"],
                n_blocks=s["n_blocks"],
                batch_s_median=round(s["batch_seconds"]["median"], 1),
                host=s["host"],
            )
            if s["backend"] != cfg["backend"]:
                row["error"] = f"ran with backend {s['backend']}"
            g = s.get("gpu")
            if g:
                row.update(
                    gpu_util_mean=g["util_percent_mean"],
                    gpu_util_max=g["util_percent_max"],
                    gpu_mem_max_mib=g["mem_used_mib_max"],
                )
            if ref is None:
                ref = out
                row["max_abs_diff_vs_ref"] = 0
            else:
                row["max_abs_diff_vs_ref"] = compare(ref, out)
                shutil.rmtree(out, ignore_errors=True)
        print({k: row.get(k) for k in fields}, flush=True)
        w.writerow(row)
        fp.flush()
    fp.close()
    if a.keep_ref and ref:
        shutil.copytree(ref, a.keep_ref, dirs_exist_ok=True)
        print(f"reference output copied to {a.keep_ref}", flush=True)


if __name__ == "__main__":
    main()
