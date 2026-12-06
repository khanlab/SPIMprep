"""Run workflow/scripts/mvstitcher_fusion.py on a benchmark input with one config.

usage: run_fusion_config.py SCRIPT INPUT_DIR INPUT_ZARR OUT_ZARR STATS_JSON CONFIG_JSON
CONFIG_JSON: {"backend", "n_workers", "pool", "out_chunks": [z, y, x], "channel_name"}
"""

import json
import os
import sys
import types


class P(dict):
    __getattr__ = dict.__getitem__


script, in_dir, in_zarr, out_zarr, stats_json, cfg = sys.argv[1:7]
cfg = json.loads(cfg)
oc = cfg["out_chunks"]
threads = int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count()))
snakemake = types.SimpleNamespace(
    input=P(
        zarr=in_zarr,
        metadata_json=os.path.join(in_dir, "SPIM.json"),
        affines=os.path.join(in_dir, "affines.npz"),
    ),
    output=P(zarr=out_zarr),
    params=P(
        fusion_opts={
            "pool": cfg.get("pool", "processes"),
            "output_chunksize": {"z": oc[0], "y": oc[1], "x": oc[2]},
        },
        backend=cfg["backend"],
        n_workers=int(cfg["n_workers"]),
        channels=[cfg.get("channel_name", "ch")],
        reg_channel_index=1,
        stats_json=stats_json,
    ),
    threads=threads,
)
sys.argv = [script]
exec(
    compile(open(script).read(), script, "exec"),
    {"snakemake": snakemake, "__name__": "__main__", "__file__": script},
)
