#!/bin/bash
#SBATCH -J lwk_alpha_mix
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-24:00
#SBATCH -p medium
#SBATCH --mem=100000
#SBATCH --account=price
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_alpha_mix_joint_%A.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/african_subgroups/lwk/run_alpha_mix_joint_%A.err

set -euo pipefail
REPO=/n/groups/price/jordan/h2xancestry
DIR=${REPO}/scripts/reviews/nature_communications/african_subgroups/lwk
module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/multisusie2
python "${DIR}/fit_alpha_mix.py"
