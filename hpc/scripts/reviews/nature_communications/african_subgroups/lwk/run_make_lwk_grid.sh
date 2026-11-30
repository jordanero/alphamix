#!/bin/bash
#SBATCH -J lwk_grid
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-08:00
#SBATCH -p short
#SBATCH --mem=50000
#SBATCH --account=price
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_make_lwk_grid_%A.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_make_lwk_grid_%A.err

set -euo pipefail
REPO=/n/groups/price/jordan/h2xancestry
module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/multisusie2
SCRIPT=${REPO}/scripts/reviews/nature_communications/african_subgroups/lwk/make_lwk_grid.py
python "${SCRIPT}"
