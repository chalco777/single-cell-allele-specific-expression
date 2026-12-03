# Execution report — incomplete research study

The README was read and execution began in its specified order. The supplied 18-page paper was read in full; a dedicated local scientific environment, literature/data audits, a provisional model and numerical development experiments were produced. **The research objective has not been achieved.** No primary baseline ran, no significant real dataset was downloaded, and there is no evidence that the candidate outperforms any baseline. Shell DNS/network restrictions block required installation and acquisition. Offline work also identified a numerical integration limitation that must be resolved before scientific use.

`README.md` was left unchanged. Its original/current SHA256 is `6f018ddec7af0f6e5fea6bae2f9ae96727e811083a125dc52674df71cfdb62bf`. The user authorized at most 100 GB data, all local CPU cores and no paid services; the local runtime reports 10 logical CPUs. No paid or external compute was used.

## Deliverable status

| README requirement | Actual result |
|---|---|
| Read supplied methods paper first | Complete: all 18 pages, including tables, references and captions; extracted text and concise package entries in `literature/`. |
| Dedicated environment and three baselines | Partial: workspace-local offline conda clone exported to `environment.yml`; missing scDALI, airpart, DAESC, scanpy/anndata and rpy2. Install failures preserved in logs. |
| Deep recent literature review | Targeted recent review and challenge matrix written; bibliography has verified identifiers, with missing author metadata/blocked supplements explicitly marked. A comprehensive systematic/novelty review is not complete. |
| Score candidates, acquire/process ≥2 significant compatible datasets | Candidate audit completed provisionally; **0 downloaded, 0 processed, no eligible final pair selected**. Data QC and baseline real-data reproduction are unperformed. |
| Novel statistical model, specification, code/tests/example | Provisional v1 implemented. The candidate combination is described; originality and biological utility are unverified. |
| Simulate and validate | 11 numerical tests pass; 64-feature exploratory study and independent integration stress check executed. Confirmatory null calibration/FDR/power study remains undone. |
| Three-baseline head-to-head on ≥2 real datasets | **Not run.** Author-package runners are unvalidated scaffolding and do not constitute benchmark results. |
| Iteration to supported superiority or thorough negative result | Neither established. Numerical failure documented; infrastructure-blocked work is not a negative biological finding. |
| Figures | Five figure pairs (PDF + 300-dpi PNG) from model design/development only. Required real-data, downsampling, UMAP and version-improvement figures await actual experiments. |
| Append-only progress and final report | `PROGRESS.md` contains timestamped steps and mutable top status. This report documents the incomplete execution and how to resume. |

## Candidate model and rationale

v1 models ALT molecules conditional on informative total using a beta-binomial likelihood plus extra mass at both monoallelic endpoints. The endpoint mass depends on an independent capture-quality covariate and preserves the conditional mean. Donor random intercepts represent cells nested in people; a donor-shared orientation mixture avoids treating phase uncertainty independently in each cell. Externally anchored ambient proportions and mapping offsets affect the observation model. An optional fixed graph penalty encourages related context coefficients to share information.

This combines ideas motivated by scDALI's state modeling, airpart's context sharing and DAESC's donor structure, while adding capture-linked endpoint mass relative to those three likelihoods. It does **not** introduce donor effects, continuous covariates, bias adjustment or allelic mixtures for the first time. Recent ASPEN/MIXALIME and ambient work constrain novelty claims. The prototype does not implement across-gene EB, an end-to-end phasing/counting pipeline, genotype uncertainty, donor random slopes, adaptive quadrature or million-cell scaling. See [MODEL.md](methods/novel/v1/MODEL.md) for equations, biological meanings, bounds, inference and limitations.

Importantly, RNA-only biological intercepts, mapping bias, contamination and dropout can be confounded. Technical anchors are fixed inputs, not independently estimated from these RNA counts. A comparison that gives such information only to v1 must be labeled an augmented-input analysis. n=0 supplies no information to this conditional model; n=1 cannot identify BB dispersion or endpoint inflation. Strong monoallelic expression alone is not evidence of imprinting or technical dropout.

## Actual numerical results

The fixed protocol was written before any model fitting: [PROTOCOL.md](benchmarks/PROTOCOL.md). Formal success requires calibration first and a supported power improvement over the best of all three comparators across two independent compatible studies; none of those criteria has been met.

Eleven unit/numerical tests pass, including probability normalization and mean, agreement with SciPy beta-binomial probabilities, independent adaptive integration on a small case, allele-exchange symmetry with technical anchors, uninformative zero totals, autodiff gradients, design/count validation and recovery of a known synthetic effect. An initial three-test precision failure was fixed by enforcing float64; both failure and passing logs are retained. Passing these tests verifies limited implementation properties, not statistical calibration.

The development study attempted 64 synthetic features, each with 20 donors ×25 cells. It varied generating coverage 3/10/30 and effects 0/.8, with an additional gamma-Poisson allele generator. Each test refit null/full models at B=39 bootstrap draws with two optimizer starts and Q=25 integration nodes. All raw feature outputs and source/protocol snapshots are retained. Actual wall time was **236.86 s on 10 workers**; maximum observed worker-process peak RSS was **296.81 MiB**. RSS is a worker high-water mark that may include previous jobs; it is not per-feature incremental memory.

| Generator | Coverage setting | Null rejected / attempted | Effect .8 rejected / attempted | Invalid tests |
|---|---:|---:|---:|---:|
| Endpoint BB | 3 | 1/8 | 7/8 | 1 alternative test (failed bootstrap fit) |
| Endpoint BB | 10 | 0/8 | 8/8 | 0 |
| Endpoint BB | 30 | 0/8 | 8/8 | 0 |
| Gamma-Poisson allele stress | 10 | 0/8 | 8/8 | 0 |

These small counts cannot establish type-I error/FDR control. For example, 0/8 has a Wilson 95% upper bound of .324; 1/8 has upper bound .471. B=39 has p-value floor .025, inadequate for a transcriptome-wide BH study. Complete-case ROC-AUC/AP were 1.0 on this easy small development contrast, excluding the invalid test; this is descriptive, model-family-dependent evidence and carries **no superiority or generalization claim**. One invalid alternative test remains in attempted-feature denominators; its potential discovery is bounded rather than imputed.

Replaying the invalid test located an abnormal null-optimizer termination in bootstrap draw 38 (zero-based), at the upper concentration bound κ≈9,897. Raising to five starts and 1,000 iterations did not clear the termination. The projected gradient was small (~.000157), but the software conservatively retained the failure because the optimizer had not declared success. This suggests a numerical boundary/weak-identifiability problem rather than proving a biological effect; the original invalid result was not replaced. See `simulations/results/v1_development/failure_diagnostics.json`.

An independent integration stress check found a material problem: at generating donor SD .9, 100 cells/donor and coverage setting 30, fixed Q=25 integration differed from adaptive integration by **−3.374 log-likelihood units**; Q=75 differed by **+2.521** at its own fitted parameters. The integration was not reliable simply by raising Q to 75. At donor SD .4 and 25 cells/donor, Q=75 was much closer (difference about −.0000103). These results demonstrate a numerical limit, not a model-power deficit. Adaptive integration or another verified inference scheme is the next technical requirement. Development p-values at fixed Q remain exploratory.

## Baselines and real data

| Primary method | Installed/run? | Project result |
|---|---|---|
| scDALI | No | Source install fails DNS. Author-supported Python ≥3.6,<3.10 also requires a separate compatibility environment from the 3.12 prototype. |
| airpart | No | Bioconductor resolves no hosts. Its context-only LRT with donor/nuisance formulas needs verification; its documented continuous spline support must be respected. |
| DAESC | No | GitHub installation fails DNS. No package example or published-data reproduction performed. |

Candidate scoring, reasons for exclusion and unresolved metadata are in [DATASETS.md](data/DATASETS.md). Cuomo endoderm is a promising baseline reproduction/discovery candidate; an independent F1 organoid/activation study remains conditional on true biological replication and accessible allelic/phase inputs. A small package example or total-expression-only matrix cannot satisfy this requirement. The three specified 2026 Nature articles were identified as TenK10K companion studies with overlapping cohorts. The deposited individual WGS VCFs require access approval, so that resource was skipped per the README; open association summaries are useful evidence but insufficient as ASE input.

No allele/QC distributions, real discoveries, eQTL concordance, control recovery, UMAP, replication, downsampling or baseline runtime measurements exist in this project yet. Static imprinted/X-linked genes do not automatically validate differential ASE; autosomal non-imprinted genes can have true cis-ASE and cannot be called ground-truth negatives.

## Artifacts and commands

- [Paper summaries](literature/methods_summary.md), [challenge review](literature/ase_challenges.md), [references](literature/refs.bib).
- [Actual environment inventory](logs/environment_check.json), [setup/resumption instructions](scripts/SETUP.md), [baseline runner status](methods/baselines/STATUS.md).
- [Source/model specification](methods/novel/v1/MODEL.md), [development scope](simulations/DEVELOPMENT.md), [raw development results](simulations/results/v1_development/raw.jsonl), [summary](simulations/results/v1_development/summary.csv), [quadrature diagnostics](simulations/results/v1_quadrature.json).
- Figures: [model components](figures/fig_method_schematic_v1.pdf), [null QQ/rejections](figures/fig_simulation_null_v1_development.pdf), [development sensitivity/runtime](figures/fig_simulation_power_runtime_v1_development.pdf), [ROC/PR](figures/fig_simulation_roc_pr_v1_development.pdf), [parameter estimates](figures/fig_parameter_estimates_v1_development.pdf). Corresponding PNGs are alongside the PDFs.

From the project root:

```sh
OMP_NUM_THREADS=1 .envs/ase-novel/bin/python -m unittest discover -s methods/novel/v1/tests -v
OMP_NUM_THREADS=1 .envs/ase-novel/bin/python -m methods.novel.v1.example
MPLCONFIGDIR="$PWD/.mplconfig" .envs/ase-novel/bin/python -m simulations.summarize_development
```

To repeat the development experiment without overwriting the original outputs:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .envs/ase-novel/bin/python -m simulations.run_development --replicates 8 --draws 39 --workers 10 --out simulations/results/v1_development_repeat
```

Source snapshots correspond to the actual run hashes; a later protocol clarification corrected airpart continuous-formula support independently of simulation outcomes. The statistical thresholds, seeds and data gates were not relaxed. No real benchmark command is advertised as validated.

## Remaining work in dependency order

Restore shell network access; finish required dependencies and a supported scDALI environment; inspect/audit installed baseline tests; finish the novelty/data-availability review; verify an eligible independent dataset pair and acquire/process it with checksums; reproduce a published baseline real-data result; replace or guard unreliable integration and diagnose sparse-fit failures; freeze a fresh validation version and run adequately powered simulations plus equal-input/augmented-input ablations; then run all three real-data comparators, bootstrap uncertainty, replication/downsampling and the missing figures. Iterate only with untouched confirmation evidence. Until those steps succeed, this is an incomplete prototype study, not the completed deliverable or a thorough negative scientific result.
