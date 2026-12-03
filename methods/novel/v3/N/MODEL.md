# N: Continuous fused lasso

Read ../COMMON.md as a normative part of this complete standalone model.

## Generative model and likelihood

eta=alpha+b_i+S_i*(theta_g,bin(t)+c_i*t); penalty=lambda*sum_k abs(theta_k-theta_(k-1)).

All cell likelihoods multiply within each donor before integrating the shared Gaussian intercept, random response and donor orientation. Donor marginal likelihoods multiply across independent donors. This model is fitted on its own; no p-value from another new model is substituted, except the four prespecified internal score components in O.

## Parameters, biology and priors

theta: regime levels; lambda: boundary sparsity.
Allelic regimes change at a few boundaries. Shared coverage-EB priors, orientation identifiability and proper secondary priors are specified in COMMON.md.

## Inference and test

TV-selected local score improvement; rerun selection per resample. H0 removes every biological state-mean component, retaining technical and variance nuisance terms. Fit under H0 only for the primary test. Selection/tuning/combination is part of each resampled statistic. Secondary parameter estimates are labeled separately and are unavailable if not identified or implemented. Return gene_id, pvalue, effect, diagnostics including null fit, integration, artifact provenance, resample failures and p-value floor.

## Assumptions, identifiability and limitations

Bin resolution and selection uncertainty. Piecewise response with interpretable boundaries is a prospective advantage, not a measured result. Do not interpret state association as causal regulation. Random effects do not correct complete donor-state confounding. All COMMON.md restrictions apply.

## Difference from each baseline

scDALI: explicit donor marginal integration, EB and regulatory orientation together with the added mechanism above; continuous states and kernel testing alone are not new.
airpart: explicit donor hierarchy/orientation and the added mechanism; cross-gene sharing, partitions and shrinkage alone are not new.
DAESC: added mechanism above and cross-gene null-score framework; donor random effects, implicit regulatory phase and continuous covariates are established prior art.
Closest comparator: airpart. Required mechanism ablation is this model versus A on identical observations and Monte Carlo budget.
