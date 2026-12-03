#!/bin/bash
#SBATCH --job-name=v3-ase
#SBATCH --output=logs/v3/ase-%A_%a.txt
#SBATCH --partition=defq610
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=0-108%24
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python -B -m methods.novel.v3.run fit --model "${1:?model ID}" --chunk "$SLURM_ARRAY_TASK_ID" --resamples 99999 --workers "$SLURM_CPUS_PER_TASK" --scheme "${2:-permutation}"
