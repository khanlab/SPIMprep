#!/bin/bash
#SBATCH --job-name=fusebench-prep
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=128
#SBATCH --mem=400G
#SBATCH --time=4:00:00
#SBATCH --tmp=3000G
#SBATCH --output=%x_%j.log
# Prepare a fusion benchmark input: run the pipeline up to registration for one
# subject on this node (work dir in node-local /tmp, intermediates kept), then
# save a one-channel z-slab of the flatfield-corrected tiles + affines to OUT.
#
# usage: sbatch prepare_inputs.sbatch REPO SAMPLES_TSV SUBJECT ACQ OUT [CHANNEL Z0 NZ]
set -euo pipefail
REPO=$1; SAMPLES=$2; SUBJ=$3; ACQ=$4; OUT=$5
CH=${6:-1}; Z0=${7:-1024}; NZ=${8:-256}
WORK=/tmp/fusebench_prep_$SLURM_JOB_ID
ROOT=$OUT/prep_bids
mkdir -p $OUT
cd $REPO
B=sub-${SUBJ}_sample-brain_acq-${ACQ}
W=$WORK/sub-$SUBJ/micr
snakemake --cores $SLURM_CPUS_PER_TASK --notemp \
  --config samples=$SAMPLES root=$ROOT work=$WORK \
  $W/${B}_desc-flatcorr_SPIM.zarr $W/${B}_desc-mvstitchedflatcorr_affines.npz
python $REPO/testing/fusion_benchmarks/crop_inputs.py \
  $W/${B}_desc-flatcorr_SPIM.zarr $ROOT/sub-$SUBJ/micr/${B}_SPIM.json \
  $W/${B}_desc-mvstitchedflatcorr_affines.npz \
  $OUT/input_${SUBJ}_ch${CH}_z${Z0}_n${NZ} --channel $CH --z0 $Z0 --nz $NZ
du -sh $OUT/input_${SUBJ}_ch${CH}_z${Z0}_n${NZ}
