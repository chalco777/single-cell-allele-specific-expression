#!/bin/bash
#SBATCH --job-name=ase-setup
#SBATCH --output=logs/setup-%j.txt
#SBATCH --partition=defq15
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
set -euo pipefail
bash cluster/setup.sh
