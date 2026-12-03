# F: iPSC aberration-aware

Read ../COMMON.md as a normative part of this complete standalone model.

## Generative model and likelihood

Z_ir~two-state Markov chain; magnitude emission from donor-segment pooled ASE; rho_ir=P(Z_ir=aberrant); L_g=product_i L_gi^(1-rho_ir).

All cell likelihoods multiply within each donor before integrating the shared Gaussian intercept, random response and donor orientation. Donor marginal likelihoods multiply across independent donors. This model is fitted on its own; no p-value from another new model is substituted, except the four prespecified internal score components in O.

## Parameters, biology and priors

rho_ir: aberration probability, not a DNA-confirmed CNV; transition persistence.
Broad line-segment abnormalities confound regulation. Shared coverage-EB priors, orientation identifiability and proper secondary priors are specified in COMMON.md.

## Inference and test

A weighted score, donor-line weights fixed externally to target block. H0 removes every biological state-mean component, retaining technical and variance nuisance terms. Fit under H0 only for the primary test. Selection/tuning/combination is part of each resampled statistic. Secondary parameter estimates are labeled separately and are unavailable if not identified or implemented. Return gene_id, pvalue, effect, diagnostics including null fit, integration, artifact provenance, resample failures and p-value floor.

## Assumptions, identifiability and limitations

RNA cannot confirm LOH/CNV; biased downweighting can remove genuine biology. Robustness to segment-wide culture artifacts is a prospective advantage, not a measured result. Do not interpret state association as causal regulation. Random effects do not correct complete donor-state confounding. All COMMON.md restrictions apply.

## Difference from each baseline

scDALI: explicit donor marginal integration, EB and regulatory orientation together with the added mechanism above; continuous states and kernel testing alone are not new.
airpart: explicit donor hierarchy/orientation and the added mechanism; cross-gene sharing, partitions and shrinkage alone are not new.
DAESC: added mechanism above and cross-gene null-score framework; donor random effects, implicit regulatory phase and continuous covariates are established prior art.
Closest comparator: DAESC. Required mechanism ablation is this model versus A on identical observations and Monte Carlo budget.
