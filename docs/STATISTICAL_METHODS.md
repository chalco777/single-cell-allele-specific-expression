# Statistical implementation and result definitions

The [manuscript Methods](manuscript/manuscript.md#methods) gives the full statistical narrative. This file maps it to executable sources.

| Component | Source | Practical detail |
| --- | --- | --- |
| Shared count validation and SNP processing | `scripts/process_cuomo.py` | Integer counts, matched axes, GRCh37 annotation and coverage |
| Shared genotype and eligibility filters | `scripts/prepare_cuomo_benchmark.py` | RNA pseudobulk 0.02–0.98; donor/cell/read thresholds |
| Primary continuous inputs and learning | `methods/novel/v3/data.py` | Frozen 2,707 genes; target-chromosome exclusion |
| Beta-binomial null | `methods/novel/v3/null.py` | Donor random intercept, EB priors and adaptive quadrature |
| Score tests and local alternative approximations | `methods/novel/v3/models.py` | Twelve mechanisms, selection and resampling |
| Analytic tails and sequential terminal values | `methods/novel/v3/inference.py` | Nuisance projection, Davies and Besag–Clifford |
| Current H | `methods/novel/v3/h_score.py` | Dynamic dispersion with Mammen donor multipliers |
| Current J and O | `methods/novel/v3/jo_fast.py` | Weighted multiscale test and equal-weight ACAT |
| Native DAESC and airpart | `methods/novel/v3/baseline_native.R` | Natural spline 3 df; airpart no-partition day test |
| Native scDALI | `methods/novel/v3/baseline_scdali.py` | scDALI-Het linear/RBF with donor covariates |
| Simulation truth | `methods/novel/v3/simulation.py` | 18 mechanisms, conditional beta-binomial observations |
| Joint uncertainty and null audit | `cluster/cuomo_null_audit.py` | Joint 200-family block aggregation |
| Recompute human figures | `figures/cuomo_20261105/make_figures.py` | Independent BH, overlap, retention and replication checks |

## Read the model revisions in order

`COMMON.md` and each `MODEL.md` preserve the initial specifications. Subsequent amendments define the active inference revisions:

1. `benchmarks/PROTOCOL_v3.md`: common donor/score framework.
2. `benchmarks/PROTOCOL_v3_JO_FAST.md`: active J/O analytic implementations.
3. `benchmarks/PROTOCOL_v3_H_SCORE.md`: active H donor-score multiplier revision.
4. `benchmarks/CUOMO_CALIBRATION_INTERPRETATION_20261105.md`: interpret calibration by mechanism and depth.

A planned generative component does not imply that its alternative parameters were all fitted. A uses a global centered cubic polynomial, although the helper is named `spline`. N uses a local quadratic fused-lasso fit. O's fast implementation has analytic ACAT tails and does not perform the earlier planned outer resampling. H score v1 names an inference revision within generation v3.

## Definitions that matter

| Quantity | Definition and denominator |
| --- | --- |
| Type-I overview | Recorded rejections at raw p ≤ 0.05 / all attempted nulls |
| Valid-only heatmap | Recorded rejections / nulls with valid p-values |
| Numerical missingness | Invalid or unavailable outputs / all attempted outputs |
| Simulation recall | TP/(TP+FN), after BH within a 13-feature family |
| Family FDR | Mean FP/max(R,1) across the 200 families |
| PR precision | TP/(TP+FP) at the selected raw-p threshold |
| Human candidate | Usable p-value with BH q ≤ 0.05 in the 2,707-gene universe |
| Jaccard | Intersection of two candidate lists / their union |
| Depth retention | Full-depth candidates retained / all original full-depth candidates |
| Donor replication among evaluable | Renewed BH significance / evaluable training candidates |
| Donor replication of the original list | Renewed BH significance / all training candidates |

The 48-scenario mixed FDR mean used with power differs from the 54-scenario mean that includes all-null stresses. FDR is an expectation of false-discovery proportions; a raw p-value or BH q-value does not assign a posterior probability that an individual candidate is real. Human overlap is agreement rather than an accuracy truth set.

The saved full data retain native warnings, failures, eligibility and historical gate status. Current interpretation is mechanism-specific, with calibration and numerical availability considered together.
