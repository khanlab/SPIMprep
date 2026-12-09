#!/bin/bash
# usage: run_bench.sh tag backend workers pool nz
source /tmp/work/venv/bin/activate
W=/tmp/work/run/work/sub-as316f1/micr
M=/tmp/work/run/bids/sub-as316f1/micr/sub-as316f1_sample-brain_acq-blaze4x_SPIM.json
python /tmp/work/scripts/bench_fusion.py $W/sub-as316f1_sample-brain_acq-blaze4x_desc-flatcorr_SPIM.zarr $M /tmp/work/bench/subpixel_affines.npz /tmp/work/bench/fused_$1.zarr --backend $2 --workers $3 --pool $4 --z0 1024 --nz $5 --channel 1 --chunk ${6:-256} 2>&1 | grep -E "RESULT|Error|error" | grep -v Warning
