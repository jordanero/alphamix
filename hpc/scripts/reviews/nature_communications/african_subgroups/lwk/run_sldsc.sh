#!/bin/bash
#SBATCH -J lwk_sldsc
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-02:00
#SBATCH -p short
#SBATCH --mem=24000
#SBATCH --account=price
#SBATCH --array=1-50%20
#SBATCH --requeue
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_sldsc_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_sldsc_%A_%a.err

set -euo pipefail
REPO=/n/groups/price/jordan/h2xancestry
ROOT=${REPO}/data/reviews/nature-communications/african_subgroups/lwk
TRAIT_LIST=${REPO}/data/sumstats/jordans_trait_list.txt
TRAIT=$(awk -v line="$((SLURM_ARRAY_TASK_ID + 1))" 'NR == line {print $1}' "${TRAIT_LIST}")
[[ -n "${TRAIT}" ]] || { echo "No trait for task ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }
[[ -s "${ROOT}/validation/ldscores.tsv" ]] || { echo "Missing LD-score validation manifest" >&2; exit 1; }

LDSC=/n/groups/price/jordan/pkgs/ldsc/ldsc.py
SUMSTATS=/n/groups/price/ldsc/sumstats_formatted_2024/sumstats/${TRAIT}.sumstats
GRID=${ROOT}/ldscores/maf_grid_lwk/maf_grid_lwk.
BASELINE=${REPO}/data/ldscores/1000G_EUR_Phase3/baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins.
WEIGHTS=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/weights/weights.hm3_noMHC.
FRQ=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC.
OUT_DIR=${ROOT}/sldsc/baselineLD2.2_plus_maf_grid_lwk
OUT=${OUT_DIR}/${TRAIT}
TMP_DIR=${OUT_DIR}/.tmp_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}_${SLURM_RESTART_COUNT:-0}
STAGED=${TMP_DIR}/${TRAIT}
[[ -s "${SUMSTATS}" ]] || { echo "Missing summary statistics: ${SUMSTATS}" >&2; exit 1; }
for suffix in log results delete part_delete blocks; do
    [[ ! -e "${OUT}.${suffix}" ]] || { echo "Refusing existing output: ${OUT}.${suffix}" >&2; exit 1; }
done
mkdir -p "${OUT_DIR}"
[[ ! -e "${TMP_DIR}" ]] || { echo "Refusing existing task temp directory: ${TMP_DIR}" >&2; exit 1; }
mkdir -p "${TMP_DIR}"
cleanup() {
    for suffix in log results delete part_delete blocks; do rm -f "${STAGED}.${suffix}"; done
    rmdir "${TMP_DIR}" 2>/dev/null || true
}
trap cleanup EXIT
module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/ldsc
python "${LDSC}" \
    --set-jk-seps-wo-filtering \
    --h2 "${SUMSTATS}" \
    --ref-ld-chr "${GRID},${BASELINE}" \
    --w-ld-chr "${WEIGHTS}" \
    --overlap-annot \
    --frqfile-chr "${FRQ}" \
    --print-coefficients \
    --print-delete-vals \
    --out "${STAGED}"
for suffix in log results delete part_delete blocks; do
    [[ -s "${STAGED}.${suffix}" ]] || { echo "Missing S-LDSC output: ${STAGED}.${suffix}" >&2; exit 1; }
done
rg -q "Analysis finished at" "${STAGED}.log"
for suffix in log results delete part_delete blocks; do mv "${STAGED}.${suffix}" "${OUT}.${suffix}"; done
