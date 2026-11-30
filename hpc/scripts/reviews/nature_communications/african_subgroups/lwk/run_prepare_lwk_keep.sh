#!/bin/bash
#SBATCH -J lwk_keep
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-01:00
#SBATCH -p short
#SBATCH --mem=8000
#SBATCH --account=price
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_prepare_lwk_keep_%A.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_prepare_lwk_keep_%A.err

set -euo pipefail
REPO=/n/groups/price/jordan/h2xancestry
module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/multisusie2
python "${REPO}/scripts/reviews/nature_communications/african_subgroups/lwk/prepare_lwk_keep.py"
