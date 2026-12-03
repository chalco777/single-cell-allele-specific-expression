#!/bin/bash
#SBATCH --job-name=v3-baseline
#SBATCH --output=logs/v3/baseline-%A_%a.txt
#SBATCH --partition=defq610
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=0-108%24
set -euo pipefail
source cluster/env.sh
if [[ "$1" == scdali ]]; then
  conda activate "$PWD/.envs/cluster-scdali"
  export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"
  python -B -m methods.novel.v3.baseline_scdali --chunk "$SLURM_ARRAY_TASK_ID" --variant "${2:-linear}"
else
  conda activate "$PWD/.envs/cluster-main"
  Rscript methods/novel/v3/baseline_native.R "$1" "$SLURM_ARRAY_TASK_ID" "${2:-linear}"
fi
