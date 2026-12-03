#!/bin/bash
#SBATCH --job-name=v3-workflow
#SBATCH --output=logs/v3/%x-%A_%a.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python -B cluster/v3_pipeline.py task "${1:?stage}"
