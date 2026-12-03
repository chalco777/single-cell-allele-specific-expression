#!/bin/bash
#SBATCH --job-name=ase-nlopt-fix
#SBATCH --output=logs/nlopt-fix-%j.txt
#SBATCH --partition=defq15
#SBATCH --time=00:45:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
conda install -y --solver=libmamba --strict-channel-priority --freeze-installed --override-channels -c conda-forge 'cmake<4' nlopt
Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org"));install.packages("nloptr",lib=Sys.getenv("R_LIBS_USER"));stopifnot(requireNamespace("nloptr",quietly=TRUE))'
