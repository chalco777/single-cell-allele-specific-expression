#!/bin/bash
#SBATCH --job-name=v3-resource-watch
#SBATCH --output=logs/v3/resource-watch-%j.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=512M
set -euo pipefail
source cluster/env.sh
.envs/cluster-main/bin/python -B -u cluster/v3_resources.py watch
