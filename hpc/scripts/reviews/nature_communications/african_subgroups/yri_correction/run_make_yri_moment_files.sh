#!/bin/bash
#SBATCH -J yri_maf_moments
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-06:00
#SBATCH -p short
#SBATCH --mem=32000
#SBATCH --account=price
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/yri_correction/run_make_yri_moment_files_%A.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/yri_correction/run_make_yri_moment_files_%A.err

set -euo pipefail

REPO_DIR=/n/groups/price/jordan/h2xancestry
SCRIPT=${REPO_DIR}/scripts/reviews/nature_communications/african_subgroups/yri_correction/make_yri_moment_files.py

module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/multisusie2

python "${SCRIPT}"
