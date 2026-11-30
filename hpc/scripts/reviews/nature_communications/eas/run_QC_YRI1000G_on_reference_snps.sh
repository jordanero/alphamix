#!/bin/bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-04:00
#SBATCH -p short
#SBATCH --mem=40000
#SBATCH --account=price
#SBATCH --array=1-22
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/run_QC_YRI1000G_on_reference_snps_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/run_QC_YRI1000G_on_reference_snps_%A_%a.err

set -euo pipefail

# Build YRI PLINK/frequency files on a chosen reference SNP universe.
#
# Default target is 1000G EAS because the Nature Communications EAS
# extension needs explicit YRI MAF=0 values for EAS-reference variants.
# Set TARGET_POP=EUR to reproduce the EUR-reference SNP universe pattern.
#
# This follows scripts/one_time_scipts/run_QC_YRI1000G.sh, but downloads
# one chromosome VCF at a time and deletes it after PLINK finishes.

module load plink/1.90b7.7_20241022

REPO_DIR=/n/groups/price/jordan/h2xancestry
TARGET_POP=${TARGET_POP:-EAS}
FORCE=${FORCE:-0}
KEEP_VCF=${KEEP_VCF:-0}

if [[ -z "${CHR:-}" ]]; then
  CHR=${SLURM_ARRAY_TASK_ID:-${1:-}}
fi
if [[ -z "${CHR}" ]]; then
  echo "Error: set CHR, pass CHR as the first argument, or run as a SLURM array."
  exit 1
fi

if [[ -z "${TARGET_REF_PREFIX:-}" ]]; then
  case "${TARGET_POP}" in
    EAS)
      TARGET_REF_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/plink_files/1000G.EAS.QC
      ;;
    EUR)
      TARGET_REF_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EUR_Phase3/plink_files/1000G.EUR.QC
      ;;
    *)
      echo "Error: TARGET_REF_PREFIX is required for TARGET_POP=${TARGET_POP}."
      exit 1
      ;;
  esac
fi

YRI_KEEP_FILE=${YRI_KEEP_FILE:-${REPO_DIR}/data/plink/1000G_YRI/list_id.txt}
OUT_DIR=${OUT_DIR:-${REPO_DIR}/data/reviews/nature-communications/eas/plink/1000G_YRI_on_${TARGET_POP}}
VCF_TMP_DIR=${VCF_TMP_DIR:-${OUT_DIR}/vcf_tmp}
SNPLIST_DIR=${SNPLIST_DIR:-${OUT_DIR}/snplists}

VCF_BASENAME=ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf
VCF_GZ=${VCF_TMP_DIR}/${VCF_BASENAME}.gz
VCF=${VCF_TMP_DIR}/${VCF_BASENAME}
VCF_URL=https://hgdownload.cse.ucsc.edu/gbdb/hg19/1000Genomes/phase3/${VCF_BASENAME}.gz
SNPLIST=${SNPLIST_DIR}/1000G.${TARGET_POP}.QC.${CHR}.snplist
OUT_PREFIX=${OUT_DIR}/1000G.YRI.on_${TARGET_POP}.QC.${CHR}

cleanup_vcf() {
  if [[ "${KEEP_VCF}" != "1" ]]; then
    rm -f "${VCF_GZ}" "${VCF}"
  fi
}
trap cleanup_vcf EXIT

mkdir -p "${OUT_DIR}" "${VCF_TMP_DIR}" "${SNPLIST_DIR}"

if [[ ! -f "${TARGET_REF_PREFIX}.${CHR}.bim" ]]; then
  echo "Error: missing target BIM ${TARGET_REF_PREFIX}.${CHR}.bim"
  exit 1
fi
if [[ ! -f "${YRI_KEEP_FILE}" ]]; then
  echo "Error: missing YRI keep file ${YRI_KEEP_FILE}"
  exit 1
fi

if [[ "${FORCE}" != "1" ]]; then
  for suffix in bed bim fam frq log nosex; do
    if [[ -e "${OUT_PREFIX}.${suffix}" ]]; then
      echo "Error: output exists: ${OUT_PREFIX}.${suffix}. Set FORCE=1 to overwrite."
      exit 1
    fi
  done
fi

awk '{print $2}' "${TARGET_REF_PREFIX}.${CHR}.bim" | sort -u > "${SNPLIST}"

rm -f "${VCF_GZ}" "${VCF}"
wget --no-verbose -O "${VCF_GZ}" "${VCF_URL}"
gunzip -f "${VCF_GZ}"

plink \
  --vcf "${VCF}" \
  --keep "${YRI_KEEP_FILE}" \
  --keep-allele-order \
  --extract "${SNPLIST}" \
  --make-bed \
  --out "${OUT_PREFIX}"

plink \
  --keep-allele-order \
  --bfile "${OUT_PREFIX}" \
  --freq \
  --out "${OUT_PREFIX}"
