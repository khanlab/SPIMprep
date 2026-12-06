#!/bin/bash
#SBATCH --job-name=basic-eval
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=64
#SBATCH --mem=240G
#SBATCH --time=8:00:00
#SBATCH --tmp=2000G
#SBATCH --output=%x_%j.log
# Import raw tiles for one subject (node-local), then compare BaSiC settings.
# extra basic_eval.py options via env EVAL_ARGS (e.g. "--affines affines.npz")
# usage: sbatch basic_eval.sbatch REPO SAMPLES_TSV SUBJECT ACQ OUT_DIR CONFIGS_JSON [CHANNELS...]
set -euo pipefail
REPO=$1; SAMPLES=$2; SUBJ=$3; ACQ=$4; OUT=$5; CONFIGS=$6; shift 6
CHANNELS=${@:-1 0}
# fail fast (before the ~30 min import) if the configs file is missing or invalid
python -c "import json, sys; json.load(open(sys.argv[1]))" "$CONFIGS"
WORK=/tmp/basiceval_$SLURM_JOB_ID; ROOT=$OUT/prep_bids
mkdir -p $OUT; cd $REPO
B=sub-${SUBJ}_sample-brain_acq-${ACQ}
RAW=$WORK/sub-$SUBJ/micr/${B}_desc-raw_SPIM.zarr
snakemake $RAW --cores $SLURM_CPUS_PER_TASK --notemp --config samples=$SAMPLES root=$ROOT work=$WORK
python $REPO/testing/basic_eval/basic_eval.py $RAW $ROOT/sub-$SUBJ/micr/${B}_SPIM.json $CONFIGS \
  $OUT/basic_eval_${SUBJ} --channels $CHANNELS --workers $SLURM_CPUS_PER_TASK ${EVAL_ARGS:-}
