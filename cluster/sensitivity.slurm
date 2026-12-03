#!/bin/bash
#SBATCH --job-name=cuomo-sens
#SBATCH --output=logs/sensitivity-%A_%a.txt
#SBATCH --partition=defq15
#SBATCH --time=3-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G
#SBATCH --array=0-19%1
set -euo pipefail
label=(training heldout reads_half reads_quarter)
method=(scdali novel airpart daesc_bb daesc_mix)
input="data/processed/cuomo/sensitivity/${label[$((SLURM_ARRAY_TASK_ID / 5))]}"
output="benchmarks/results/cuomo_sensitivity/${label[$((SLURM_ARRAY_TASK_ID / 5))]}"
model="${method[$((SLURM_ARRAY_TASK_ID % 5))]}"
bash cluster/run.slurm "$model" "$input" "$output"
