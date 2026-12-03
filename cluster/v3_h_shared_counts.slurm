#!/bin/bash
#SBATCH --job-name=v3-H-shared
#SBATCH --output=logs/v3/%x-%A_%a.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python -B cluster/v3_h_shared_counts.py "${1:-run}"
