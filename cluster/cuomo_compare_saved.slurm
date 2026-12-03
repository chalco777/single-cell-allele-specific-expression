#!/bin/bash
#SBATCH --job-name=cuomo-fair-compare
#SBATCH --output=logs/v3/cuomo-compare-%j.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python -B cluster/cuomo_compare_saved.py
