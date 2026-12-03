#!/bin/bash
#SBATCH --job-name=cuomo-null-audit
#SBATCH --output=logs/v3/cuomo-null-audit-%j.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python -B cluster/cuomo_null_audit.py
