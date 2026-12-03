#!/bin/bash
#SBATCH --job-name=v3-smoke
#SBATCH --output=logs/v3/smoke-%A_%a.txt
#SBATCH --partition=defq15
#SBATCH --time=2-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=0-11%12
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
models=(A B C D E F H I J M N O)
python -B -m methods.novel.v3.run fit --model "${models[$SLURM_ARRAY_TASK_ID]}" --smoke --smoke-label full --limit 20 --resamples 199 --workers "$SLURM_CPUS_PER_TASK"
