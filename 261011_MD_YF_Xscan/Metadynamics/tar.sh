#!/bin/bash
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 8
#SBATCH --partition=l40s
#SBATCH --mem 8gb
#SBATCH --time 12:00:00
#SBATCH --output=tar_%A.log
#SBATCH --mail-user=lennart.nickel@epfl.ch
#SBATCH --mail-type=ALL
#SBATCH --job-name="tar-Xscan"

# ----------------- MODULES AND ENV -----------------
module purge

# ----------------- WHAT TO PACK -----------------
SRC=/scratch/nickel/261011_MD_YF_Xscan
OUT=/scratch/nickel/261011_MD_YF_Xscan.tar.gz

START=$(date +"%s")

# -C keeps the archive rooted at the directory name instead of storing
# the whole /scratch/nickel/... path
tar -czvf "${OUT}" -C "$(dirname "${SRC}")" "$(basename "${SRC}")"
rc=$?

END=$(date +"%s")
echo "$(((END-START))) seconds ran"

if [ ${rc} -ne 0 ]; then
    echo "tar failed with exit code ${rc}"
    exit ${rc}
fi

ls -lh "${OUT}"
echo "archive written to ${OUT}"
