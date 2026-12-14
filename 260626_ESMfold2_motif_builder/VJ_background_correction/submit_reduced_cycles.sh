#!/bin/bash
# Submit ESMFold2 jobs (alpha + beta) for every epitope in BASE_DIR at the given STEP,
# with reduced cycles (num_loops=3, num_sampling_steps=50) instead of the 20/200 default.
# Usage: ./submit_reduced_cycles.sh            (uses defaults below)
#        ./submit_reduced_cycles.sh <base_dir> <step>

BASE_DIR="${1:-VJ_background_correction}"
STEP="${2:-step2}"

NUM_LOOPS=3
NUM_SAMPLING_STEPS=50

LAUNCHER=/iopsstor/scratch/cscs/rroessner/code/ESMFold2/ESMFold2_Launch.sh

for epitope_dir in "$BASE_DIR"/*/; do
    epitope=$(basename "$epitope_dir")
    step_dir="${epitope_dir}${STEP}"

    if [ ! -d "$step_dir" ]; then
        echo "[skip] $epitope: no $STEP directory"
        continue
    fi

    (
        cd "$step_dir" || exit 1
        for chain in alpha beta; do
            if [ -f "model_${chain}_seqs.csv" ]; then
                echo "[submit] $epitope/$STEP $chain"
                # Snapshot the input now and fold the snapshot, so a later
                # overwrite of model_${chain}_seqs.csv (even while the job is
                # still queued) can't change what this run folds.
                mkdir -p "./${chain}"
                cp "model_${chain}_seqs.csv" "./${chain}/input.csv"
                sbatch "$LAUNCHER" "./${chain}/input.csv" "./${chain}" \
                    --num-loops "$NUM_LOOPS" --num-sampling-steps "$NUM_SAMPLING_STEPS"
            else
                echo "[skip] $epitope/$STEP: model_${chain}_seqs.csv not found"
            fi
        done
    )
done
