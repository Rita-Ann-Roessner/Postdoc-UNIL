#!/bin/bash
# Submit one AlphaFold3 job (TCR-pMHC, precomputed MSAs) for every TCR in INPUT_CSV.
# Usage: ./submit.sh            (uses defaults below)
#        ./submit.sh <tcr_table.csv> <run_dir> [extra AF3_Launch.sh args]
#   e.g. ./submit.sh ela_cross_reactivity.csv af3 --base-seed 1
#        NUM_SEEDS=20 SAMPLES_PER_SEED=1 ./submit.sh
#
# AF3_Launch.sh builds input.csv, msas/ and inputs/ from the TCR table
# (build_input-msa.py, MSAs stitched from preMSA/AF3_models) and then folds
# them; results end up in <run_dir>/output/ (models/, metrics/, output.csv).
#
# NUM_SEEDS x SAMPLES_PER_SEED structures per complex. Seeds are independent
# model seeds; samples within a seed are diffusion samples sharing one trunk
# pass, so they cost much less than extra seeds.
NUM_SEEDS="${NUM_SEEDS:-5}"
SAMPLES_PER_SEED="${SAMPLES_PER_SEED:-5}"

cd "$(dirname "$0")" || exit 1

INPUT_CSV="${1:-ela_cross_reactivity.csv}"
RUN_DIR="${2:-af3_${NUM_SEEDS}seeds_${SAMPLES_PER_SEED}samples}"
shift $(( $# < 2 ? $# : 2 ))

LAUNCHER=/work/FAC/FBM/LLB/dgfeller/epitope_pred/rroessne/AF3/AF3_Launch.sh
ALLELES_TAB=/work/FAC/FBM/LLB/dgfeller/epitope_pred/rroessne/preMSA/Alleles_tab.txt

if [ ! -f "$INPUT_CSV" ]; then
    echo "[error] $INPUT_CSV not found"
    exit 1
fi
# A second run into the same directory would mix two runs' inputs/outputs.
if [ -d "$RUN_DIR" ]; then
    echo "[skip] $RUN_DIR already exists (remove it or pick another run dir)"
    exit 1
fi
# build_input-msa.py only warns and skips TCRs whose MHC allele has no sequence
# in Alleles_tab.txt, so the job would "succeed" with those complexes missing.
col=$(head -1 "$INPUT_CSV" | tr ',' '\n' | grep -nx "MHC_allele_a" | cut -d: -f1)
if [ -z "$col" ]; then
    echo "[error] $INPUT_CSV has no MHC_allele_a column"
    exit 1
fi
missing=$(tail -n +2 "$INPUT_CSV" | cut -d, -f"$col" | sort -u | while read -r a; do
    grep -q "^${a}[[:space:]]" "$ALLELES_TAB" || echo "$a"
done)
if [ -n "$missing" ]; then
    echo "[error] MHC allele(s) not in $ALLELES_TAB: $(echo $missing)"
    exit 1
fi

n=$(( $(wc -l < "$INPUT_CSV") - 1 ))
echo "[submit] $INPUT_CSV -> $RUN_DIR/ ($n complexes x $NUM_SEEDS seeds x $SAMPLES_PER_SEED samples)"
mkdir -p "$RUN_DIR"
sbatch --output "$RUN_DIR/%x_%j_out.txt" --error "$RUN_DIR/%x_%j_err.txt" \
    "$LAUNCHER" "$INPUT_CSV" "$RUN_DIR" \
    --num-seeds "$NUM_SEEDS" --samples-per-seed "$SAMPLES_PER_SEED" "$@"
