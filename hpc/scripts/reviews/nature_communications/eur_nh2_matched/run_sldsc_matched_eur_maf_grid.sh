#!/bin/bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-0:30
#SBATCH -p short
#SBATCH --mem=15000
#SBATCH --account=price
#SBATCH --array=1-8
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eur_nh2_matched/run_sldsc_matched_eur_maf_grid_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eur_nh2_matched/run_sldsc_matched_eur_maf_grid_%A_%a.err

set -euo pipefail

REPO_DIR=/n/groups/price/jordan/h2xancestry
LDSC_DIR=/n/groups/price/jordan/pkgs/ldsc
SS_DIR=/n/groups/price/ldsc/sumstats_formatted_2024/sumstats
LDSCORE_PREFIX=${REPO_DIR}/data/ldscores/1000G_EUR_Phase3/maf_grid/maf_grid.
BASELINELD_PREFIX=${REPO_DIR}/data/ldscores/1000G_EUR_Phase3/baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins.
WEIGHTS_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/weights/weights.hm3_noMHC.
FRQ_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC.

TARGET_SET=alkes_eas_8
TASK_ID=${SLURM_ARRAY_TASK_ID:-${1:-}}

if ! [[ "${TASK_ID}" =~ ^[0-9]+$ ]]; then
    echo "Trait index must be an integer; got '${TASK_ID}'." >&2
    exit 1
fi

MATCH_DIR=${REPO_DIR}/data/reviews/nature-communications/eur_nh2_matched/${TARGET_SET}
TRAIT_LIST=${MATCH_DIR}/eur_trait_list_for_ldsc.tsv
OUT_DIR=${MATCH_DIR}/sldsc/baselineLD2.2_plus_maf_grid

if [[ ! -s "${TRAIT_LIST}" ]]; then
    echo "Missing matched EUR trait list: ${TRAIT_LIST}" >&2
    exit 1
fi

N_TRAITS=$(( $(wc -l < "${TRAIT_LIST}") - 1 ))
if (( TASK_ID > N_TRAITS )); then
    echo "Trait index ${TASK_ID} is outside ${TARGET_SET}'s range 1-${N_TRAITS}; skipping."
    exit 0
fi
if (( TASK_ID < 1 )); then
    echo "Trait index ${TASK_ID} is outside the available range 1-${N_TRAITS}." >&2
    exit 1
fi

LINE_NUM=$((TASK_ID + 1))
TRAIT=$(awk -F $'\t' -v line="${LINE_NUM}" 'NR == line {print $1}' "${TRAIT_LIST}")
SUMSTATS=${SS_DIR}/${TRAIT}.sumstats

if [[ -z "${TRAIT}" ]]; then
    echo "Could not parse trait for index ${TASK_ID} from ${TRAIT_LIST}." >&2
    exit 1
fi

if [[ ! -s "${SUMSTATS}" ]]; then
    echo "Missing EUR sumstats for ${TRAIT}: ${SUMSTATS}" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"
OUT_PREFIX=${OUT_DIR}/${TRAIT}
LOG_FILE=${OUT_PREFIX}.log
RESULTS_FILE=${OUT_PREFIX}.results
PART_DELETE_FILE=${OUT_PREFIX}.part_delete
BLOCKS_FILE=${OUT_PREFIX}.blocks

CMD=(
    python "${LDSC_DIR}/ldsc.py"
    --set-jk-seps-wo-filtering
    --h2 "${SUMSTATS}"
    --ref-ld-chr "${LDSCORE_PREFIX},${BASELINELD_PREFIX}"
    --w-ld-chr "${WEIGHTS_PREFIX}"
    --overlap-annot
    --frqfile-chr "${FRQ_PREFIX}"
    --print-coefficients
    --print-delete-vals
    --out "${OUT_PREFIX}"
)

printf 'Running matched EUR S-LDSC for %s trait index %s/%s: %s\n' "${TARGET_SET}" "${TASK_ID}" "${N_TRAITS}" "${TRAIT}"
printf 'Sumstats: %s\n' "${SUMSTATS}"
printf 'Output prefix: %s\n' "${OUT_PREFIX}"
printf 'Command:'
printf ' %q' "${CMD[@]}"
printf '\n'

if [[ "${DRY_RUN:-0}" == "1" ]]; then
    exit 0
fi

if [[ "${FORCE:-0}" != "1" && -s "${LOG_FILE}" && -s "${RESULTS_FILE}" && -s "${PART_DELETE_FILE}" && -s "${BLOCKS_FILE}" ]]; then
    printf 'Skipping %s because required S-LDSC outputs already exist. Set FORCE=1 to rerun.\n' "${TRAIT}"
    exit 0
fi

module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/ldsc

"${CMD[@]}"
