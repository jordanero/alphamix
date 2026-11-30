#!/bin/bash
#SBATCH -J lwk_extract
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-06:00
#SBATCH -p short
#SBATCH --mem=40000
#SBATCH --account=price
#SBATCH --array=1-22%4
#SBATCH --requeue
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_extract_lwk_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_extract_lwk_%A_%a.err

set -euo pipefail
module load plink/1.90b7.7_20241022

REPO=/n/groups/price/jordan/h2xancestry
ROOT=${REPO}/data/reviews/nature-communications/african_subgroups/lwk
CHR=${SLURM_ARRAY_TASK_ID}
KEEP=${ROOT}/plink/list_id.txt
REF=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC.${CHR}.bim
OUT=${ROOT}/plink/1000G.LWK.on_EUR.QC.${CHR}
TMP=${ROOT}/plink/vcf_tmp/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}_${SLURM_RESTART_COUNT:-0}
SNPLIST=${TMP}/1000G.EUR.QC.${CHR}.snplist
STAGED=${TMP}/1000G.LWK.on_EUR.QC.${CHR}
VCF_BASE=ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf
VCF_GZ=${TMP}/${VCF_BASE}.gz
URL=https://hgdownload.soe.ucsc.edu/gbdb/hg19/1000Genomes/phase3/${VCF_BASE}.gz

for path in "${KEEP}" "${REF}"; do
    [[ -s "${path}" ]] || { echo "Missing input: ${path}" >&2; exit 1; }
done
[[ $(wc -l < "${KEEP}") -eq 76 ]] || { echo "Keep file does not have 76 rows" >&2; exit 1; }
for suffix in bed bim fam frq log nosex; do
    [[ ! -e "${OUT}.${suffix}" ]] || { echo "Refusing existing output: ${OUT}.${suffix}" >&2; exit 1; }
done
[[ ! -e "${TMP}" ]] || { echo "Refusing existing task temp directory: ${TMP}" >&2; exit 1; }
mkdir -p "${TMP}"
awk '{print $2}' "${REF}" | sort -u > "${SNPLIST}"

cleanup() {
    rm -f "${VCF_GZ}" "${SNPLIST}"
    for suffix in bed bim fam frq log nosex; do rm -f "${STAGED}.${suffix}"; done
    rmdir "${TMP}" 2>/dev/null || true
}
trap cleanup EXIT

wget --no-verbose --tries=5 --timeout=60 --retry-connrefused -O "${VCF_GZ}" "${URL}"
gzip -t "${VCF_GZ}"
plink \
    --vcf "${VCF_GZ}" \
    --keep "${KEEP}" \
    --keep-allele-order \
    --extract "${SNPLIST}" \
    --make-bed \
    --out "${STAGED}"
plink --keep-allele-order --bfile "${STAGED}" --freq --out "${STAGED}"

for suffix in bed bim fam frq log; do
    [[ -s "${STAGED}.${suffix}" ]] || { echo "Missing PLINK output: ${STAGED}.${suffix}" >&2; exit 1; }
done
[[ $(wc -l < "${STAGED}.fam") -eq 76 ]] || { echo "PLINK FAM does not have 76 samples" >&2; exit 1; }
diff <(awk '{print $2}' "${KEEP}" | sort) <(awk '{print $2}' "${STAGED}.fam" | sort)
[[ $(wc -l < "${STAGED}.bim") -eq $(( $(wc -l < "${STAGED}.frq") - 1 )) ]] || {
    echo "PLINK BIM/FRQ row counts differ" >&2; exit 1;
}
for suffix in bed bim fam frq log; do mv "${STAGED}.${suffix}" "${OUT}.${suffix}"; done
if [[ -e "${STAGED}.nosex" ]]; then mv "${STAGED}.nosex" "${OUT}.nosex"; fi
