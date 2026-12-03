#!/bin/bash
#SBATCH --job-name=v3-dependency-watch
#SBATCH --output=logs/v3/dependency-watch-%j.txt
#SBATCH --partition=defq610
#SBATCH --qos=liuzlab_qos
#SBATCH --time=6-23:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=256M
set -euo pipefail
cd /home/adrianc/sc2_project_20261030_full
.envs/cluster-main/bin/python -B cluster/v3_dependency_watch.py
