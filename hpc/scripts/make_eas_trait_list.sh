#!/usr/bin/env bash
set -euo pipefail

# Select nonredundant EAS traits from all EAS summary statistics represented in
# sumstats_formatted_2024. Shared LDSC files are read-only inputs; the only
# output is written inside this repository.

BASE_DIR="/n/groups/price/jordan/h2xancestry"
SUMSTATS_ROOT="/n/groups/price/ldsc/sumstats_formatted_2024"

METADATA_FILE="${SUMSTATS_ROOT}/summary_statistics_2024.txt"
EAS_H2_FILE="${SUMSTATS_ROOT}/sldsc_heritabilities_EAS_2024.txt"
EAS_RG_FILE="${SUMSTATS_ROOT}/ldsc_genetic_correlations_trait_pairs_EAS_2024.txt"
OUT_FILE="${BASE_DIR}/data/sumstats/jordans_trait_list_eas.txt"

python3 "${BASE_DIR}/scripts/make_trait_list_for_population.py" \
    --metadata "${METADATA_FILE}" \
    --h2 "${EAS_H2_FILE}" \
    --rg "${EAS_RG_FILE}" \
    --out "${OUT_FILE}" \
    --min-h2-z 6 \
    --min-nh2 10000 \
    --max-rg2 0.1
