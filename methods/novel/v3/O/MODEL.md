# O: Omnibus

Read ../COMMON.md as a normative part of this complete standalone model.

## Generative model and likelihood

Shared BB donor model; alternative is a finite mixture over linear, spline, GP and donor-slope response families.

All cell likelihoods multiply within each donor before integrating the shared Gaussian intercept, random response and donor orientation. Donor marginal likelihoods multiply across independent donors. This model is fitted on its own; no p-value from another new model is substituted, except the four prespecified internal score components in O.

## Parameters, biology and priors

omega_k=1/4 fixed combination weights; family index describes response shape.
Unknown response shape needs a calibrated ensemble. Shared coverage-EB priors, orientation identifiability and proper secondary priors are specified in COMMON.md.

## Inference and test

ACAT of four component p-values followed by outer calibration. H0 removes every biological state-mean component, retaining technical and variance nuisance terms. Fit under H0 only for the primary test. Selection/tuning/combination is part of each resampled statistic. Secondary parameter estimates are labeled separately and are unavailable if not identified or implemented. Return gene_id, pvalue, effect, diagnostics including null fit, integration, artifact provenance, resample failures and p-value floor.

## Assumptions, identifiability and limitations

ACAT is established prior art, not itself new; dependent approximate p-values need outer calibration. Robustness to unknown shape is a prospective advantage, not a measured result. Do not interpret state association as causal regulation. Random effects do not correct complete donor-state confounding. All COMMON.md restrictions apply.

## Difference from each baseline

scDALI: explicit donor marginal integration, EB and regulatory orientation together with the added mechanism above; continuous states and kernel testing alone are not new.
airpart: explicit donor hierarchy/orientation and the added mechanism; cross-gene sharing, partitions and shrinkage alone are not new.
DAESC: added mechanism above and cross-gene null-score framework; donor random effects, implicit regulatory phase and continuous covariates are established prior art.
Closest comparator: scDALI / DAESC. Required mechanism ablation is this model versus A on identical observations and Monte Carlo budget.
