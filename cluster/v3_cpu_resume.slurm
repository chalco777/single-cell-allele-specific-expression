#!/bin/bash
#SBATCH --job-name=v3-cpu-resume
#SBATCH --output=logs/v3/%x-%A_%a.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --array=0-4%5
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
python -B cluster/v3_cpu_resume.py run --workers 8
