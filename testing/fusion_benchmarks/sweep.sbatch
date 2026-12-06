#!/bin/bash
#SBATCH --job-name=fusebench
#SBATCH --cpus-per-task=128
#SBATCH --mem=450G
#SBATCH --time=12:00:00
#SBATCH --tmp=1000G
#SBATCH --output=%x_%j.log
# extra sweep.py options via env SWEEP_ARGS (e.g. "--full-graph 2501 3")
# usage: sbatch [--gres=gpu:1] sweep.sbatch REPO INPUT_DIR CONFIGS_JSON RESULTS_CSV [KEEP_REF_DIR]
set -euo pipefail
REPO=$1; IN=$2; CONFIGS=$3; RESULTS=$4; KEEP_REF=${5:-}
hostname; nvidia-smi -L 2>/dev/null || true
python $REPO/testing/fusion_benchmarks/sweep.py $IN $CONFIGS $RESULTS --workdir /tmp/fusebench_$SLURM_JOB_ID ${KEEP_REF:+--keep-ref $KEEP_REF} ${SWEEP_ARGS:-}
