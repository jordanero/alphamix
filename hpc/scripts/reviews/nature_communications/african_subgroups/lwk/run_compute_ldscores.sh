#!/bin/bash
#SBATCH -J lwk_ldscores
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-04:00
#SBATCH -p short
#SBATCH --mem=30000
#SBATCH --account=price
#SBATCH --array=1-22%12
#SBATCH --requeue
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_compute_ldscores_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_compute_ldscores_%A_%a.err

set -euo pipefail
REPO=/n/groups/price/jordan/h2xancestry
CHR=${SLURM_ARRAY_TASK_ID}
LDSC=/n/groups/price/jordan/pkgs/ldsc/ldsc.py
BED=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC.${CHR}
PRINT_SNPS=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/list.txt
PREFIX=${REPO}/data/reviews/nature-communications/african_subgroups/lwk/ldscores/maf_grid_lwk/maf_grid_lwk.${CHR}
TMP_DIR=${REPO}/data/reviews/nature-communications/african_subgroups/lwk/ldscores/maf_grid_lwk/.tmp_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}_${SLURM_RESTART_COUNT:-0}
STAGED=${TMP_DIR}/maf_grid_lwk.${CHR}

[[ -s "${PREFIX}.annot.gz" ]] || { echo "Missing annotation: ${PREFIX}.annot.gz" >&2; exit 1; }
for suffix in l2.ldscore.gz l2.M l2.M_5_50 log; do
    [[ ! -e "${PREFIX}.${suffix}" ]] || { echo "Refusing existing output: ${PREFIX}.${suffix}" >&2; exit 1; }
done
[[ ! -e "${TMP_DIR}" ]] || { echo "Refusing existing task temp directory: ${TMP_DIR}" >&2; exit 1; }
mkdir -p "${TMP_DIR}"
cleanup() {
    for suffix in l2.ldscore.gz l2.M l2.M_5_50 log; do rm -f "${STAGED}.${suffix}"; done
    rmdir "${TMP_DIR}" 2>/dev/null || true
}
trap cleanup EXIT
module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/ldsc
python "${LDSC}" \
    --print-snps "${PRINT_SNPS}" \
    --ld-wind-cm 1 \
    --out "${STAGED}" \
    --bfile "${BED}" \
    --annot "${PREFIX}.annot.gz" \
    --l2
for suffix in l2.ldscore.gz l2.M l2.M_5_50 log; do
    [[ -s "${STAGED}.${suffix}" ]] || { echo "Missing LD-score output: ${STAGED}.${suffix}" >&2; exit 1; }
done
rg -q "Analysis finished at" "${STAGED}.log"
for suffix in l2.ldscore.gz l2.M l2.M_5_50 log; do mv "${STAGED}.${suffix}" "${PREFIX}.${suffix}"; done
