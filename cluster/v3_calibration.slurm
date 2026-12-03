#!/bin/bash
#SBATCH --job-name=v3-cal
#SBATCH --output=logs/v3/cal-%A_%a.txt
#SBATCH --partition=defq610
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=0-35%24
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
models=(A B C D E F H I J M N O)
coverage=(3 10 30)
python -B -m methods.novel.v3.calibrate --stage development --model "${models[$((SLURM_ARRAY_TASK_ID / 3))]}" --coverage "${coverage[$((SLURM_ARRAY_TASK_ID % 3))]}" --generator "${1:-DAESC_BB}" --scheme "${2:-permutation}" --resamples 199
