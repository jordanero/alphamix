#!/bin/bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-0:30
#SBATCH -p short
#SBATCH --mem=15000
#SBATCH --account=price
#SBATCH --array=1-50%10
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/infinitesimal_effects/run_sldsc_chisq50_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/infinitesimal_effects/run_sldsc_chisq50_%A_%a.err

set -euo pipefail

REPO_DIR=/n/groups/price/jordan/h2xancestry
LDSC_DIR=/n/groups/price/jordan/pkgs/ldsc
SS_DIR=/n/groups/price/ldsc/sumstats_formatted_2024/sumstats
TRAIT_LIST=${REPO_DIR}/data/sumstats/jordans_trait_list.txt
LDSCORE_PREFIX=${REPO_DIR}/data/ldscores/1000G_EUR_Phase3/maf_grid/maf_grid.
BASELINELD_PREFIX=${REPO_DIR}/data/ldscores/1000G_EUR_Phase3/baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins.
WEIGHTS_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/weights/weights.hm3_noMHC.
FRQ_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC.
OUT_DIR=${REPO_DIR}/data/reviews/nature-communications/infinitesimal-effects/chisq-max-50/sldsc/baselineLD2.2_plus_maf_grid
CHISQ_MAX=50

TASK_ID=${SLURM_ARRAY_TASK_ID:-${1:-}}

if [[ -z "${TASK_ID}" ]]; then
    echo "Usage: sbatch $0" >&2
    echo "   or: bash $0 <1-based trait index>" >&2
    exit 1
fi
if ! [[ "${TASK_ID}" =~ ^[0-9]+$ ]]; then
    echo "Trait index must be an integer; got '${TASK_ID}'." >&2
    exit 1
fi
if [[ ! -s "${TRAIT_LIST}" ]]; then
    echo "Missing trait list: ${TRAIT_LIST}" >&2
    exit 1
fi

N_TRAITS=$(awk -F $'\t' 'NR > 1 && $1 != "" {n++} END {print n + 0}' "${TRAIT_LIST}")
N_UNIQUE_TRAITS=$(awk -F $'\t' 'NR > 1 && $1 != "" && !seen[$1]++ {n++} END {print n + 0}' "${TRAIT_LIST}")
if (( N_TRAITS != 50 )); then
    echo "Expected 50 traits in ${TRAIT_LIST}; found ${N_TRAITS}." >&2
    exit 1
fi
if (( N_UNIQUE_TRAITS != 50 )); then
    echo "Expected 50 unique traits in ${TRAIT_LIST}; found ${N_UNIQUE_TRAITS}." >&2
    exit 1
fi
if (( TASK_ID < 1 || TASK_ID > N_TRAITS )); then
    echo "Trait index ${TASK_ID} is outside the available range 1-${N_TRAITS}." >&2
    exit 1
fi

LINE_NUM=$((TASK_ID + 1))
TRAIT=$(awk -F $'\t' -v line="${LINE_NUM}" 'NR == line {print $1; exit}' "${TRAIT_LIST}")
if [[ -z "${TRAIT}" ]]; then
    echo "Could not parse trait ${TASK_ID} from ${TRAIT_LIST}." >&2
    exit 1
fi

SUMSTATS=${SS_DIR}/${TRAIT}.sumstats
if [[ ! -s "${SUMSTATS}" ]]; then
    echo "Missing formatted summary statistics for ${TRAIT}: ${SUMSTATS}" >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"
OUT_PREFIX=${OUT_DIR}/${TRAIT}
REQUIRED_OUTPUTS=(
    "${OUT_PREFIX}.log"
    "${OUT_PREFIX}.results"
    "${OUT_PREFIX}.delete"
    "${OUT_PREFIX}.part_delete"
    "${OUT_PREFIX}.blocks"
)

N_EXISTING=0
N_NONEMPTY=0
for OUTPUT in "${REQUIRED_OUTPUTS[@]}"; do
    if [[ -e "${OUTPUT}" ]]; then
        N_EXISTING=$((N_EXISTING + 1))
    fi
    if [[ -s "${OUTPUT}" ]]; then
        N_NONEMPTY=$((N_NONEMPTY + 1))
    fi
done
if (( N_NONEMPTY == ${#REQUIRED_OUTPUTS[@]} )) && [[ "${FORCE:-0}" != "1" ]]; then
    echo "All required outputs already exist for ${TRAIT}; skipping. Set FORCE=1 to rerun."
    exit 0
fi
if (( N_EXISTING > 0 )) && [[ "${FORCE:-0}" != "1" ]]; then
    echo "Partial outputs already exist for ${TRAIT}; refusing to overwrite. Set FORCE=1 to rerun." >&2
    exit 1
fi

CMD=(
    python "${LDSC_DIR}/ldsc.py"
    --set-jk-seps-wo-filtering
    --h2 "${SUMSTATS}"
    --ref-ld-chr "${LDSCORE_PREFIX},${BASELINELD_PREFIX}"
    --w-ld-chr "${WEIGHTS_PREFIX}"
    --overlap-annot
    --frqfile-chr "${FRQ_PREFIX}"
    --chisq-max "${CHISQ_MAX}"
    --print-coefficients
    --print-delete-vals
    --out "${OUT_PREFIX}"
)

printf 'Running chi-square-%s S-LDSC for trait %s/%s: %s\n' \
    "${CHISQ_MAX}" "${TASK_ID}" "${N_TRAITS}" "${TRAIT}"
printf 'Sumstats: %s\n' "${SUMSTATS}"
printf 'Output prefix: %s\n' "${OUT_PREFIX}"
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
