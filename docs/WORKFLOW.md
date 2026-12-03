# Workflow and reproducible commands

Run commands from the repository root. This workflow follows the same organization as the tandem-repeat repository: inputs, preprocessing, statistical analysis and interpretation.

## 1. Inspect the release and create an environment

```bash
conda env create -f environment.yml
conda activate ase-analysis
python scripts/verify_release.py
python scripts/reproduce_saved_results.py
```

The portable environment supports saved-result analysis, plots and proposed methods. It is not a historical lockfile. Exact recorded Python requirements are in `cluster/main-requirements.txt` and `cluster/scdali-requirements.txt`; the original macOS export is in `docs/provenance/environment_macos_original.yml`.

The first command checks the release SHA256 inventory. The second recalculates BH candidate sets, overlap, depth retention, held-out replication and numerical manuscript summaries from the included gene-level tables. It writes tables and a validation report under `results/recomputed/`.

## 2. Rebuild the final figures

```bash
python cluster/plot_calibration_20261108.py
python cluster/plot_power_error_20261108.py --from-plotted
python cluster/plot_precision_recall_20261109.py --from-plotted
python figures/cuomo_20261105/make_figures.py
python figures/cuomo_20261105/make_exclusive_shared.py
```

The power and PR commands deliberately use their saved plotting tables: all full remote simulation row/threshold files are not bundled. Exact average precision is preserved in `06_average_precision.csv`; the displayed PR subsample alone cannot reproduce every exact average-precision value. Figure scripts overwrite their local generated outputs and manifests. Use a fresh clone to compare release checksums afterward.

## 3. Restore the included model inputs

```bash
python scripts/restore_inputs.py
# Also create text matrices required by the R baseline adapter:
python scripts/restore_inputs.py --text-matrices
```

This joins binary parts and decompresses metadata with SHA256 checks. It restores the original primary `benchmarks/results/cuomo_pseudotime/input/` and secondary `data/processed/cuomo/benchmark_day0_day3/` layouts. Primary counts contain A and D arrays of shape 2707 × 30474; the secondary arrays contain 2707 × 15298 cells. The full primary input uses roughly 660 MB after the two int32 arrays are loaded, before intermediate model allocations. Plan several GB RAM for model reruns.

Frozen chromosome-excluded training artifacts are already in `benchmarks/results/cuomo_pseudotime/artifacts/`. Restoring inputs does not relearn or modify them. The expression PCA used for training clocks is also included. Text exports can be time-consuming but require no additional downloads.

## 4. Run proposed methods on individual genes or ranges

```bash
python scripts/run_gene.py --model A --index 0
python scripts/run_gene.py --model O --index 0
python scripts/run_gene.py --model I --start 0 --stop 25
python scripts/run_gene.py --model H --index 0
```

Outputs go to `results/recomputed/model_fits/`, never into the saved historical gene-level tables. All twelve model IDs are supported. The public runner dispatches H to its active cluster-score revision and J/O to the active fast revisions. Other models use their original score engine and permutation scheme. Defaults use maximum 99,999 resamples for real-data inference. A smaller `--resamples` setting is allowed only with `--development`, and is explicitly labeled. H has a 180-second per-gene limit.

The seed construction follows the original run namespaces. Recomputed outputs retain diagnostics, revision information and source hashes. Exact agreement with historical fits also depends on the numerical environment, frozen artifacts and historical null-fit reuse; a new run is not labeled a historical result simply because it returns a p-value.

## 5. Run native comparator variants

The original scDALI installation uses a separate Python environment. Match the source snapshot and native requirements rather than installing the old package into the modern analysis environment:

```bash
conda create --prefix .envs/scdali -c conda-forge python=3.9 pip numpy=1.26 scipy=1.10 pandas=1.5 cmake compilers make
conda activate ./.envs/scdali
cmake -S methods/baselines/vendor/chi2comb -B .envs/chi2comb-build -DCMAKE_INSTALL_PREFIX="$CONDA_PREFIX" -DCMAKE_INSTALL_LIBDIR=lib
cmake --build .envs/chi2comb-build
cmake --install .envs/chi2comb-build
export CFLAGS="-I$CONDA_PREFIX/include"
export LDFLAGS="-L$CONDA_PREFIX/lib"
python -m pip install -r cluster/scdali-requirements.txt
python -m pip install ./methods/baselines/vendor/scdali
python -m methods.novel.v3.baseline_scdali --chunk 0 --variant linear --output results/recomputed/native
python -m methods.novel.v3.baseline_scdali --chunk 0 --variant rbf --output results/recomputed/native
```

For R, create a separate environment with R 4.6, compilers, development libraries and `cmake<4`, then install the recorded packages:

```bash
mkdir -p .r-library-public
export R_LIBS_USER="$PWD/.r-library-public"
Rscript cluster/install_R.R
Rscript methods/novel/v3/baseline_native.R daesc_bb 0 linear benchmarks/results/cuomo_pseudotime/input results/recomputed/native
Rscript methods/novel/v3/baseline_native.R daesc_mix 0 spline benchmarks/results/cuomo_pseudotime/input results/recomputed/native
Rscript methods/novel/v3/baseline_native.R airpart 0 day benchmarks/results/cuomo_pseudotime/input results/recomputed/native
```

The installer targets airpart 1.20.0 and bundled DAESC 0.1.0. Set up the required Bioconductor dependencies, including SingleCellExperiment and smurf. The historical complete Linux setup is retained in `cluster/setup.sh`, including its library/compiler configuration and validation. It also expects raw preprocessing artifacts, so use it as a record of that cluster setup rather than an installation command for a compact fresh clone.

Native adapters process 25 genes per chunk; chunks 0–108 cover all 2,707 genes. Run different chunks in separate outputs or with the original locking rules. Keep warnings and failed fits.

## 6. Regenerate simulations

`methods/novel/v3/simulation.py` implements the 18 generators and independent synthetic training panels. `sim_inputs.py` freezes shared count inputs. `calibrate.py`, `cluster/v3_pipeline.py`, `cluster/v3_jo_runner.py`, `cluster/v3_h_score.py` and `cluster/v3_h_shared_counts.py` retain the historical routes.

The full historical campaign also depends on scheduler registries and output trees that are not bundled. For a self-contained new numerical example:

```bash
python scripts/simulate_example.py --generator I --coverage 10 --effect 0.5
python scripts/simulate_example.py --generator capture_confounded --coverage 30 --effect 0
```

This writes counts, metadata, truth and checksums under `results/recomputed/simulation_example/`. It does not claim to recreate the full confirmation campaign. The original seeds and namespaces are documented in the protocols.

## 7. Rebuild from public raw data when needed

```bash
mkdir -p data/raw data/processed/cuomo data/raw/resources
python scripts/acquire_zenodo.py 3625024 --file cell_metadata_cols.tsv --file ase_aggregated_by_donor_open_access_lines.tar.gz --file raw_counts.csv.zip
python scripts/download_references.py
python scripts/process_cuomo.py --workers 4
python scripts/process_cuomo_expression.py
python scripts/prepare_cuomo_benchmark.py
python scripts/prepare_cuomo_sensitivity.py
python -m methods.novel.v3.run prepare
python -m methods.novel.v3.run learn
```

Use a separate clone/output tree for raw reconstruction so the restored historical input manifests and artifacts are not mixed with newly generated results. Raw reconstruction needs several GB of downloads and roughly 15–25 GB or more of working storage. Acquisition verifies source checksums; preprocessing preserves raw inputs. The original preprocessing assigns donor splits using its recorded seeds.

## 8. Cluster execution and document rendering

Original SLURM wrappers remain in `cluster/`. Account, partition, module names, old job IDs and some absolute paths describe the original Skyriver environment. Adapt them before submission; the new public runner does not need those registries. No cluster jobs are automatically submitted by the release helpers.

```bash
python scripts/render_manuscript.py
```

This renders the English manuscript and existing figure assets to PDF. The Keynote file and its exports are presentation artifacts and are not edited by the analysis or manuscript scripts.
