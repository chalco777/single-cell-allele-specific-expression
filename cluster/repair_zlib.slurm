#!/bin/bash
#SBATCH --job-name=ase-zlib-fix
#SBATCH --output=logs/zlib-fix-%j.txt
#SBATCH --partition=defq15
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
set -euo pipefail
source cluster/env.sh
conda activate "$PWD/.envs/cluster-main"
conda install -y --solver=libmamba --strict-channel-priority --freeze-installed --override-channels -c conda-forge zlib
Rscript -e 'options(repos=c(CRAN="https://cloud.r-project.org")); install.packages("png",lib=Sys.getenv("R_LIBS_USER"));stopifnot(requireNamespace("png",quietly=TRUE))'
