# Source from a job submitted in the project root.
source /etc/profile.d/modules.sh
module load anaconda3/3.11
source "$(conda info --base)/etc/profile.d/conda.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export R_LIBS_USER="$PWD/.r-library-cluster" MPLCONFIGDIR="$PWD/.mplconfig-cluster"
export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1
