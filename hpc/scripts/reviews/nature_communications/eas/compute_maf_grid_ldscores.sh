#!/bin/bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-00:30
#SBATCH -p short
#SBATCH --mem=20000
#SBATCH --account=price
#SBATCH --array=1-22
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/compute_maf_grid_ldscores_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/compute_maf_grid_ldscores_%A_%a.err

set -euo pipefail

REPO_DIR=/n/groups/price/jordan/h2xancestry
LDSC_DIR=/n/groups/price/jordan/pkgs/ldsc
BED_PREFIX=/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/plink_files/1000G.EAS.QC
ANNOT_PREFIX=${REPO_DIR}/data/reviews/nature-communications/eas/ldscores/maf_grid/maf_grid
REGRESSION_SNP_KEEP_FILE=/n/groups/price/ldsc/reference_files/1000G_EAS_Phase3/1000G_hm3_noMHC.rsid
CHROM=${SLURM_ARRAY_TASK_ID}

module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/ldsc

python ${LDSC_DIR}/ldsc.py \
    --print-snps ${REGRESSION_SNP_KEEP_FILE} \
    --ld-wind-cm 1 \
    --out ${ANNOT_PREFIX}.${CHROM} \
    --bfile ${BED_PREFIX}.${CHROM} \
    --annot ${ANNOT_PREFIX}.${CHROM}.annot.gz \
    --l2
