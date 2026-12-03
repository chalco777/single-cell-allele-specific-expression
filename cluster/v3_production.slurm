#!/bin/bash
#SBATCH --job-name=v3-production-cal
#SBATCH --output=logs/v3/production-%A_%a.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --array=0-299%35
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python -B cluster/v3_production_task.py
