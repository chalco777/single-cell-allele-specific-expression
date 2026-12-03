#!/bin/bash
#SBATCH --job-name=cuomo
#SBATCH --output=logs/cuomo-%j.txt
#SBATCH --partition=defq15
#SBATCH --time=3-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
method="${1:?Supply novel, novel_bb_ablation, airpart, daesc_bb, daesc_mix, scdali or calibration}"
input="${2:-data/processed/cuomo/benchmark_day0_day3}"
output="${3:-benchmarks/results/cuomo_day0_day3/all}"
case "$method" in
  novel|novel_bb_ablation)
    python -m benchmarks.run_cuomo_python "$input" "$output" "$method" --workers "$SLURM_CPUS_PER_TASK"
    ;;
  scdali)
    conda activate "$PWD/.envs/cluster-scdali"
    export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"
    python -m benchmarks.run_cuomo_python "$input" "$output" scdali --workers "$SLURM_CPUS_PER_TASK"
    ;;
  airpart|daesc_bb|daesc_mix)
    Rscript benchmarks/run_native.R "$input" "$output" "$method" "$SLURM_CPUS_PER_TASK"
    ;;
  calibration)
    python -m simulations.run_calibration --workers "$SLURM_CPUS_PER_TASK" --families 200 --out simulations/results/v2_calibration_stable
    ;;
  *) echo "Unknown method: $method" >&2; exit 2 ;;
esac
