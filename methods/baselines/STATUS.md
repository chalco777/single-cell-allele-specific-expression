# Author baseline execution status

Exactly three primary methods: scDALI, airpart, DAESC. **None installed successfully or benchmarked.** Entry points below preserve native package results but are unvalidated until installed-package runs and published real-data reproduction succeed. Missing imports are fatal; there is no substitute test.

| Method | Verified interface | Execution issue |
|---|---|---|
| scDALI | `run_tests(A,D,model='scDALI-Het',X=...,cell_state=...,n_cores=...)`; source `PMBio/scdali/scdali/run_scdali_tests.py` inspected | Author installation guide supports Python ≥3.6,<3.10; local novel-model environment uses 3.12. Source download also fails DNS. Use an isolated legacy Python environment after network access is restored. |
| airpart | Current vignette/manual: `preprocess`, `geneCluster`, `fusedLasso`, `allelicRatio(...,DAItest=TRUE)`; native `p.value` is differential-LRT output | Bioconductor DNS failure. Donor/nuisance formula and exact LRT null must be inspected in installed source before comparing context p-values. Continuous `ns` formulas are documented; do not artificially force discretization where a supported smooth model is appropriate. |
| DAESC | Official README: `daesc_bb`, `daesc_mix`, `daesc(y,n,subj,x,xnull,...)`; raw p-value `p.value` | GitHub DNS failure. `daesc` chooses BB for <20 donors and Mix otherwise; preserve intended variant and actual convergence diagnostics. |

## Prepared-input runners

`run_scdali.py INPUT.npz OUTPUT.npz` requires arrays A,D (cells×features), X (donor/nuisance design), cell_state and feature_id. `run_daesc.R INPUT.rds OUTPUT.rds` requires a list with A,D (cells×features), subj, x, xnull, feature_id. `run_airpart.R INPUT.rds OUTPUT.rds` requires a list with `sce` and prevalidated `fusion_formula`/`ratio_formula`; its caller must explicitly record `tested_null_verified=TRUE` only after the installed LRT has been checked against the intended context-only null. This flag is an audit assertion, not validation by the runner. The SCE must already include identical retained counts and donor/context labels. No method-specific outcome-dependent filtering is added here.

Pin actual source commits/package versions on successful installation. Store complete native results plus session information and record missing/invalid p-values and fit failures on the shared eligible feature universe. These scripts are scaffolding, not evidence of a working end-to-end real benchmark.

Sources: [scDALI usage](https://pmbio.github.io/scdali/usage), [installation](https://pmbio.github.io/scdali/installation), [DAESC repository](https://github.com/gqi/DAESC), [airpart vignette](https://bioconductor.org/packages/release/bioc/vignettes/airpart/inst/doc/airpart.html), [airpart manual](https://bioconductor.org/packages/release/bioc/manuals/airpart/man/airpart.pdf).
