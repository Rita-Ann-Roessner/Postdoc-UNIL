#!/usr/bin/env bash
#
# Download a step's output.csv files (alpha + beta) from the cluster into the
# matching local atlas folders.
#
# This atlas has a folding-model level above the epitopes:
#   Remote:  <REMOTE_BASE>/<model>/<epitope>/step<N>/<chain>/output.csv
#            <REMOTE_BASE>/<model>/<epitope>/step<N>/model_<chain>.csv
#   Local:   <model>/<epitope>/step<N>/output_<chain>.csv
#            <model>/<epitope>/step<N>/input_<chain>.csv
#
# Run from this atlas directory:
#   ./download_outputs.sh                 # step0, both models
#   ./download_outputs.sh 1               # step1, both models
#   ./download_outputs.sh 1 ESMFold2      # step1, that model only

set -euo pipefail

REMOTE=rroessne@curnagl
REMOTE_BASE=/scratch/rroessne/260626_ESMfold2_motif_builder/Motif_builder_ESMFold2_Protenix

# Which step's outputs to fetch. Pass the step number as the first arg
# (e.g. ./download_outputs.sh 1); defaults to 0.
step="step${1:-0}"
shift || true

# cd to the directory the script lives in (the local atlas root)
cd "$(dirname "$0")"

# Folding models to iterate over. Pass names after the step to restrict,
# otherwise every local directory holding epitope folders is used.
if (( $# )); then
    models=("$@")
else
    models=(ESMFold2 Protenix-v2)
fi

n_ok=0
n_fail=0

for model in "${models[@]}"; do
    if [[ ! -d "$model" ]]; then
        echo "!! no local directory for model: $model" >&2
        continue
    fi

    for epi in "$model"/*/; do
        epi=${epi%/}
        epi=${epi#"$model/"}
        [[ -d "$model/$epi/$step" ]] || continue

        for chain in alpha beta; do
            # scored folds
            remote_path="$REMOTE_BASE/$model/$epi/$step/$chain/output.csv"
            local_path="$model/$epi/$step/output_${chain}.csv"

            echo ">> $model / $epi / $chain: output"
            if scp "$REMOTE:$remote_path" "$local_path"; then
                echo "   ok -> $local_path"
                n_ok=$((n_ok + 1))
            else
                echo "   FAILED: $remote_path" >&2
                n_fail=$((n_fail + 1))
            fi

            # the panel they were scored from
            remote_path="$REMOTE_BASE/$model/$epi/$step/model_${chain}.csv"
            local_path="$model/$epi/$step/input_${chain}.csv"

            echo ">> $model / $epi / $chain: input"
            if scp "$REMOTE:$remote_path" "$local_path"; then
                echo "   ok -> $local_path"
                n_ok=$((n_ok + 1))
            else
                echo "   FAILED: $remote_path" >&2
                n_fail=$((n_fail + 1))
            fi
        done
    done
done

echo "Done. $n_ok copied, $n_fail failed."
