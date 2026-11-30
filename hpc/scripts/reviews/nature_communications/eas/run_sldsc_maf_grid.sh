#!/bin/bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-0:30
#SBATCH -p short
#SBATCH --mem=15000
#SBATCH --account=price
#SBATCH --array=1-8
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/run_sldsc_maf_grid_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/run_sldsc_maf_grid_%A_%a.err

set -euo pipefail

REPO_DIR=/n/groups/price/jordan/h2xancestry
LDSC_DIR=/n/groups/price/jordan/pkgs/ldsc
SS_DIR=/n/groups/price/ldsc/sumstats_formatted_2024/sumstats
LDSCORE_PREFIX=${REPO_DIR}/data/reviews/nature-communications/eas/ldscores/maf_grid/maf_grid.
BASELINELD_PREFIX=${REPO_DIR}/data/reviews/nature-communications/eas/ldscores/baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins.
OUT_DIR=${REPO_DIR}/data/reviews/nature-communications/eas/sldsc/baselineLD2.2_plus_maf_grid
WEIGHTS_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/weights/weights.EAS.hm3_noMHC.
FRQ_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/plink_files/1000G.EAS.QC.
TRAIT_LIST=${REPO_DIR}/data/sumstats/jordans_trait_list_eas.txt

TASK_ID=${SLURM_ARRAY_TASK_ID:-${1:-}}

if [[ -z "${TASK_ID}" ]]; then
    echo "Usage: sbatch $0 or bash $0 <trait_index>" >&2
    exit 1
fi

if ! [[ "${TASK_ID}" =~ ^[0-9]+$ ]]; then
    echo "Trait index must be an integer; got '${TASK_ID}'." >&2
    exit 1
fi

N_TRAITS=$(($(wc -l < "${TRAIT_LIST}") - 1))
if (( TASK_ID < 1 || TASK_ID > N_TRAITS )); then
    echo "Trait index ${TASK_ID} is outside the available range 1-${N_TRAITS}." >&2
    exit 1
fi

LINE_NUM=$((TASK_ID + 1))
TRAIT=$(awk -v line="${LINE_NUM}" 'NR == line {print $1}' "${TRAIT_LIST}")

if [[ -z "${TRAIT}" ]]; then
    echo "Could not parse trait for index ${TASK_ID} from ${TRAIT_LIST}." >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"

CMD=(
    python "${LDSC_DIR}/ldsc.py"
    --set-jk-seps-wo-filtering
    --h2 "${SS_DIR}/${TRAIT}.sumstats"
    --ref-ld-chr "${LDSCORE_PREFIX},${BASELINELD_PREFIX}"
    --w-ld-chr "${WEIGHTS_PREFIX}"
    --overlap-annot
    --frqfile-chr "${FRQ_PREFIX}"
    --print-coefficients
    --print-delete-vals
    --out "${OUT_DIR}/${TRAIT}"
)

printf 'Running EAS S-LDSC for trait index %s: %s\n' "${TASK_ID}" "${TRAIT}"
printf 'Command:'
printf ' %q' "${CMD[@]}"
printf '\n'

if [[ "${DRY_RUN:-0}" == "1" ]]; then
    exit 0
fi

module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/ldsc

"${CMD[@]}"
