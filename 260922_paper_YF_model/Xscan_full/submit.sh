#!/bin/bash
# Submit AF3 + ESMFold2 predictions for the Xscan TCR table, 5 seeds per complex.
#
# Input  : Xscan.csv  (TCR table: cdr3_TRA/TRB, TRAV/TRAJ/TRBV/TRBJ, peptide, MHC_allele_a, species)
# Outputs: ./AF3/        (AF3 with MSA)     -> output.csv, models/, metrics/, af3_resources.csv
#          ./ESMFold2/   (ESMFold2-Fast, no MSA) -> output.csv, models/, metrics/, resources.csv
#
# Both methods run the same 60 complexes with the same 5 seeds (BASE_SEED..BASE_SEED+4),
# so the two predictors are directly comparable and reproducible. Comment out BASE_SEED
# (and the --base-seed args below) for a fresh random seed set each run.

RUN_DIR=/iopsstor/scratch/cscs/rroessner/260922_paper_YF_model/Xscan_full
TABLE="$RUN_DIR/Xscan.csv"
CODE=/iopsstor/scratch/cscs/rroessner/code

NUM_SEEDS=5
BASE_SEED=1    # fixed so AF3 and ESMFold2 use identical seeds 1..5; comment out for random

cd "$RUN_DIR" || exit 1

SEED_ARGS=(--num-seeds "$NUM_SEEDS")
[ -n "$BASE_SEED" ] && SEED_ARGS+=(--base-seed "$BASE_SEED")

# ---------------------------------------------------------------------------
# AF3 (with MSA): the launcher builds sequences + MSAs from the TCR table and
# bakes the 5 seeds into each job JSON (modelSeeds), then folds once per GPU.
# ---------------------------------------------------------------------------
echo "[submit] AF3"
sbatch "$CODE/AF3/AF3_Launch.sh" "$TABLE" "$RUN_DIR/AF3" "${SEED_ARGS[@]}"

# ---------------------------------------------------------------------------
# ESMFold2-Fast (no MSA): fold.py wants full sequences, so build them from the
# TCR table first (tiny, stdlib-only -> runs on the login node), then fold with
# 5 seeds per complex. The reference tables live on Clariden; point the build
# script's env vars at them.
# ---------------------------------------------------------------------------
echo "[submit] ESMFold2"
export MIXTCRVIZ_DATA=/iopsstor/scratch/cscs/rroessner/MixTCRviz/data_raw/CDR123
export ALLELES_TAB=/iopsstor/scratch/cscs/rroessner/preMSA/Alleles_tab.txt
mkdir -p "$RUN_DIR/ESMFold2"
python3 "$CODE/ESMFold2/build_input.py" "$TABLE" "$RUN_DIR/ESMFold2/input.csv" || {
    echo "ERROR: ESMFold2 build_input.py failed" >&2; exit 1; }
sbatch "$CODE/ESMFold2/ESMFold2_Launch.sh" "$RUN_DIR/ESMFold2/input.csv" "$RUN_DIR/ESMFold2" "${SEED_ARGS[@]}"
