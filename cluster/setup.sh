#!/bin/bash
set -euo pipefail
source cluster/env.sh
cluster_original_library_path="${LD_LIBRARY_PATH:-}"
mkdir -p "$R_LIBS_USER" logs .mplconfig-cluster
export MAKEFLAGS="-j${SLURM_CPUS_PER_TASK:-4}"
if [[ ! -d .envs/cluster-main/conda-meta ]]; then
  conda create -y --solver=libmamba --strict-channel-priority --prefix "$PWD/.envs/cluster-main" --override-channels -c conda-forge python=3.12 pip 'r-base=4.6' compilers make pkg-config libcurl libxml2 openssl zlib 'cmake<4' nlopt
fi
conda activate "$PWD/.envs/cluster-main"
conda install -y --solver=libmamba --strict-channel-priority --freeze-installed --override-channels -c conda-forge zlib 'cmake<4' nlopt
python -m pip install -r cluster/main-requirements.txt
python -m pip install torch==2.10.0 --index-url https://download.pytorch.org/whl/cpu
Rscript cluster/install_R.R
Rscript scripts/check_airpart.R
python -m unittest discover -s methods/novel/v1/tests -v
python -m unittest discover -s methods/novel/v2/tests -v
python scripts/audit_cuomo_resume.py --output logs/cluster-input-audit.json
conda env export > cluster/main-linux-environment.yml
python -m pip freeze > cluster/main-linux-pip.txt
Rscript -e 'sessionInfo(); print(installed.packages()[,c("Package","Version")])' > cluster/R-linux-session.txt
if [[ ! -d .envs/cluster-scdali/conda-meta ]]; then
  conda create -y --solver=libmamba --strict-channel-priority --prefix "$PWD/.envs/cluster-scdali" --override-channels -c conda-forge python=3.9 pip 'numpy=1.26' 'scipy=1.10' 'pandas=1.5' compilers make 'cmake<4' pkg-config
fi
conda activate "$PWD/.envs/cluster-scdali"
cmake -S methods/baselines/vendor/chi2comb -B .envs/chi2comb-linux-build -DCMAKE_INSTALL_PREFIX="$CONDA_PREFIX" -DCMAKE_INSTALL_LIBDIR=lib
cmake --build .envs/chi2comb-linux-build --parallel "${SLURM_CPUS_PER_TASK:-4}"
ctest --test-dir .envs/chi2comb-linux-build --output-on-failure
cmake --install .envs/chi2comb-linux-build
export CFLAGS="-I$CONDA_PREFIX/include ${CFLAGS:-}"
export LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib ${LDFLAGS:-}"
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:${LD_LIBRARY_PATH:-}"
python -m pip install -r cluster/scdali-requirements.txt
python -m pip install ./methods/baselines/vendor/scdali
python -m pytest --pyargs scdali.test -q
conda list --explicit > cluster/scdali-linux-explicit.txt
python -m pip freeze > cluster/scdali-linux-pip.txt
# The runners retain per-feature errors; verify native execution on one gene.
python -m benchmarks.run_cuomo_python data/processed/cuomo/benchmark_day0_day3 benchmarks/results/cluster_smoke scdali --workers 1 --limit 1
conda activate "$PWD/.envs/cluster-main"
export LD_LIBRARY_PATH="$CONDA_PREFIX/lib:$cluster_original_library_path"
python -m benchmarks.run_cuomo_python data/processed/cuomo/benchmark_day0_day3 benchmarks/results/cluster_smoke novel --workers 1 --limit 1
for method in airpart daesc_bb daesc_mix; do
  Rscript benchmarks/run_native.R data/processed/cuomo/benchmark_day0_day3 benchmarks/results/cluster_smoke "$method" 1 1
done
python -c 'import json,pathlib; p=pathlib.Path("benchmarks/results/cluster_smoke"); rows=[json.loads((p/(m+".jsonl")).read_text().splitlines()[0]) for m in ("novel","scdali")]; assert all(r["pvalue"] is not None for r in rows), rows'
Rscript -e 'for(m in c("airpart","daesc_bb","daesc_mix")){x<-readRDS(file.path("benchmarks/results/cluster_smoke",paste0(m,".rds")));stopifnot(length(x$results)==1,is.finite(x$results[[1]]$pvalue))}'
