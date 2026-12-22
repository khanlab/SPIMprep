#!/usr/bin/env bash
# Run the Snakemake pipeline and the standalone pipeline on the same Blaze
# acquisition, then compare the outputs with `pytest --regression`.
#
#   tests/regression/run_regression.sh BLAZE_DIR OUT_DIR [CORES]
#
# Run from the SPIMprep repo root with the pixi `default` environment installed
# (pixi install -e default) and spimprep-core installed in the active Python.
# Use a small acquisition (e.g. a subset made with
#   python -m spimprep_core.testing subset SRC OUT --tiles-x 1 2 --tiles-y 22 23 --z 820 916).
set -euo pipefail
BLAZE_DIR=$(realpath "$1")
OUT=$(realpath -m "$2")
CORES=${3:-$(nproc)}
REPO=$(git rev-parse --show-toplevel)
mkdir -p "$OUT"
# the tiles in the folder, named explicitly: measurementInfo.txt is that of the
# whole acquisition
TILES_X=$(ls "$BLAZE_DIR" | sed -nE 's/.*_Blaze\[0*([0-9]+) x .*/\1/p' | sort -nu | xargs)
TILES_Y=$(ls "$BLAZE_DIR" | sed -nE 's/.*_Blaze\[[0-9]+ x 0*([0-9]+)\].*/\1/p' | sort -nu | xargs)

# Snakemake: one sample, CPU, no QC report / niftis; keep temp files (affines)
printf 'subject\tsample\tacq\tstain_0\tstain_1\tstain_2\tsample_path\nreg\tbrain\tblaze\tcFos\tGFAP\tYOPRO\t%s\n' \
  "$BLAZE_DIR" > "$OUT/samples.tsv"
cat > "$OUT/regression_config.yml" <<YAML
samples: $OUT/samples.tsv
root: $OUT/snakemake/bids
work: $OUT/snakemake/work
gpu: false
work_disk_gb:
stitching_qc:
  enabled: false
import_blaze:
  threads: $CORES
  subset_tiles_x: [${TILES_X// /, }]
  subset_tiles_y: [${TILES_Y// /, }]
YAML
SM_ZARR="$OUT/snakemake/bids/sub-reg/micr/sub-reg_sample-brain_acq-blaze_SPIM.ome.zarr"
(cd "$REPO" && pixi run -e default snakemake "$SM_ZARR" --cores "$CORES" --notemp \
  --configfile config/config.yml "$OUT/regression_config.yml")

# standalone, same settings (the Snakemake config translation keeps the former
# Snakemake behaviour of always applying the background-tile heuristic, see
# workflow/lib/spimprep_config.py, so do the same here)
spimprep run "$BLAZE_DIR" "$OUT/standalone/out.ome.zarr" --work "$OUT/standalone/work" \
  --tiles-x $TILES_X --tiles-y $TILES_Y --channels cFos GFAP YOPRO -j "$CORES" --fusion-backend numpy \
  --set registration.exclude_background_min_tiles=0

export SPIMPREP_REGRESSION_SNAKEMAKE="$SM_ZARR"
export SPIMPREP_REGRESSION_STANDALONE="$OUT/standalone/out.ome.zarr"
export SPIMPREP_REGRESSION_SNAKEMAKE_AFFINES="$OUT/snakemake/work/sub-reg/micr/sub-reg_sample-brain_acq-blaze_spimprep/affines.npz"
export SPIMPREP_REGRESSION_STANDALONE_AFFINES="$OUT/standalone/work/affines.npz"
python -m spimprep_core.compare "$SPIMPREP_REGRESSION_SNAKEMAKE" "$SPIMPREP_REGRESSION_STANDALONE"
python -m pytest "$REPO/spimprep_core/tests/test_regression.py" --regression -v
