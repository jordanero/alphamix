#!/bin/bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-24:00
#SBATCH -p medium
#SBATCH --mem=100000
#SBATCH --account=price
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eur_nh2_matched/run_alpha_mix_matched_eur_joint_%A.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eur_nh2_matched/run_alpha_mix_matched_eur_joint_%A.err

set -euo pipefail

REPO_DIR=/n/groups/price/jordan/h2xancestry
LDSCORE_PREFIX=${REPO_DIR}/data/ldscores/1000G_EUR_Phase3/maf_grid/maf_grid
BASELINELD_PREFIX=${REPO_DIR}/data/ldscores/1000G_EUR_Phase3/baselineLD2.2_no_maf_bins/baselineLD_no_maf_bins
EUR_MAF_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC
AFR_MAF_PREFIX=${REPO_DIR}/data/af/1000G_EUR_Phase3/1000G.EUR.QC

TARGET_SET=alkes_eas_8

MATCH_DIR=${REPO_DIR}/data/reviews/nature-communications/eur_nh2_matched/${TARGET_SET}
TRAIT_LIST=${MATCH_DIR}/eur_trait_list_for_ldsc.tsv
LDSC_RESULTS_DIR=${MATCH_DIR}/sldsc/baselineLD2.2_plus_maf_grid
OUT_DIR=${MATCH_DIR}/alpha_mix/baselineLD2.2_plus_maf_grid
OUT_PREFIX=${OUT_DIR}/${TARGET_SET}_w_unconstrained

if [[ ! -s "${TRAIT_LIST}" ]]; then
    echo "Missing matched EUR trait list: ${TRAIT_LIST}" >&2
    exit 1
fi

N_TRAITS=$(( $(wc -l < "${TRAIT_LIST}") - 1 ))
printf 'Preparing matched EUR alpha_mix for %s with %s traits.\n' "${TARGET_SET}" "${N_TRAITS}"
printf 'Trait list: %s\n' "${TRAIT_LIST}"
printf 'S-LDSC results dir: %s\n' "${LDSC_RESULTS_DIR}"
printf 'Output prefix: %s\n' "${OUT_PREFIX}"

if [[ "${DRY_RUN:-0}" == "1" ]]; then
    exit 0
fi

MISSING=0
while IFS=$'\t' read -r TRAIT _; do
    if [[ "${TRAIT}" == "trait_identifier" ]]; then
        continue
    fi
    for SUFFIX in results delete part_delete; do
        if [[ ! -s "${LDSC_RESULTS_DIR}/${TRAIT}.${SUFFIX}" ]]; then
            echo "Missing S-LDSC ${SUFFIX} for ${TRAIT}: ${LDSC_RESULTS_DIR}/${TRAIT}.${SUFFIX}" >&2
            MISSING=1
        fi
    done
done < "${TRAIT_LIST}"

if [[ "${MISSING}" == "1" ]]; then
    echo "Cannot run alpha_mix until all matched EUR S-LDSC outputs exist." >&2
    exit 1
fi

mkdir -p "${OUT_DIR}"

module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/multisusie2

python -c "import sys;
sys.path.append('${REPO_DIR}/scripts');
import pandas as pd;
import ldsc_utils;
traits = pd.read_csv('${TRAIT_LIST}', sep='\t').iloc[:, 0];
ldsc_utils.get_alpha_from_grid_across_traits_pmix_thresholded(
    results_dir='${LDSC_RESULTS_DIR}',
    traits=traits,
    in_sample_annotation_prefix_list=['${LDSCORE_PREFIX}', '${BASELINELD_PREFIX}'],
    grid_annotation_prefix='${LDSCORE_PREFIX}',
    out_path_prefix='${OUT_PREFIX}',
    european_maf_prefix='${EUR_MAF_PREFIX}',
    african_maf_prefix='${AFR_MAF_PREFIX}',
    african_maf_suffix='MAF_afr_v2.txt',
    pmix_threshold=None,
    allow_w_out_of_range=True,
)"
