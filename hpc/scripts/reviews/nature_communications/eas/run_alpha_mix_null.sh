#!/bin/bash
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-1:30
#SBATCH -p short
#SBATCH --mem=60000
#SBATCH --account=price
#SBATCH -o /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/run_alpha_mix_null_%A.out
#SBATCH -e /n/groups/price/jordan/h2xancestry/scripts/reviews/nature_communications/eas/run_alpha_mix_null_%A.err

set -euo pipefail

REPO_DIR=/n/groups/price/jordan/h2xancestry

module load conda/miniforge3
eval "$(conda shell.bash hook)"
conda activate /home/jor6523/.conda/envs/multisusie2

python "${REPO_DIR}/scripts/reviews/nature_communications/eas/fit_alpha_mix.py" \
    --mode joint \
    --fit-name joint_null_alpha \
    --null-alpha-mix \
    --alpha-mix-suffix alpha_mix_null \
    "$@"
