#!/bin/bash
#SBATCH --job-name=cuomo-sim
#SBATCH --output=logs/sim-%A_%a.txt
#SBATCH --partition=defq15
#SBATCH --time=3-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=32G
#SBATCH --array=0-11%1
set -euo pipefail
coverage=(3 10 30)
method=(scdali airpart daesc_bb daesc_mix)
input="simulations/results/v2_calibration_stable/coverage_${coverage[$((SLURM_ARRAY_TASK_ID / 4))]}"
model="${method[$((SLURM_ARRAY_TASK_ID % 4))]}"
bash cluster/run.slurm "$model" "$input" "$input/baselines"
