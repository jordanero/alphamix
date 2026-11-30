#!/bin/bash
#SBATCH -J lwk_align
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-02:00
#SBATCH -p short
#SBATCH --mem=16000
#SBATCH --account=price
#SBATCH --array=1-22%8
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_align_lwk_maf_%A_%a.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_align_lwk_maf_%A_%a.err

set -euo pipefail
REPO=/n/groups/price/jordan/h2xancestry
module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/multisusie2
SCRIPT=${REPO}/scripts/reviews/nature_communications/african_subgroups/lwk/align_lwk_maf.py
python "${SCRIPT}" --chrom "${SLURM_ARRAY_TASK_ID}"
