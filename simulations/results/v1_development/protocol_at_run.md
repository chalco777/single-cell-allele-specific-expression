# Frozen evaluation protocol — 2026-10-29

Written before any novel-model simulations or fitting. This file distinguishes the research target from a small development run. No public data have yet been acquired and no package reproduction has passed.

## Target and comparators

Primary estimand: within-donor differential *mean* allelic fraction across cell types/states, conditional on donor, informative coverage, and specified technical covariates. Balanced allelic expression (mean 0.5), donor-to-donor disease contrasts, and changes in allelic variance are separate targets; do not pool their p-values or discovery counts.

Use exactly scDALI, airpart and DAESC. Use scDALI-Het for context heterogeneity, airpart's documented differential-imbalance test, and DAESC full/null designs for the same context contrast. airpart s-values for imbalance against 0.5 are not interchangeable with differential-ASE p-values. Do not replace missing packages with custom approximate imitations. DAESC-GPU could be an implementation check, not a fourth statistical model. ASPEN is a recent mean/variance method to revisit for a variance estimand, but it is not added as a primary comparator without documented evidence of suitable multi-donor inference and active use.

The fair primary comparison is a discrete within-donor contrast with independent cell-type labels, both types represented within each donor, and externally established allele orientation. Continuous-state analyses are secondary: provide every method its supported representation and label airpart's loss from discretization. Unknown regulatory phase is a distinct stress test, not grounds for claiming superiority where methods have incompatible assumptions. scDALI and airpart require donor covariate adjustment; disease status cannot be tested alongside collinear donor fixed effects.

## Data gate

Two independent substantial open datasets, one baseline reuse and one unseen independent study, must have actual allele counts, donor IDs, context, genotype/phase provenance, adequate donor-by-context replication, and immutable downloaded raw files with checksums. Proposed counts filter: ≥20 informative donors per feature, ≥10 positive-total cells in each tested group per donor, ≥100 informative molecules per donor and ≥1,000 total molecules per feature; apply identically before outcome inspection. Reconsider only before unblinding, with a dated amendment and rationale. These are entry criteria, not claims that candidates satisfy them.

Use one SNP per gene chosen on total count alone unless externally phased, molecule-deduplicated aggregation is available. Never flip alleles using expression in the same test cells. A gene is the multiple-testing unit. All methods receive the same retained cell-feature counts and orientation. External technical anchors supplied only to the new model define an augmented-input analysis; make the equal-information primary comparison with identical preprocessing/offset opportunities and an ablation without those anchors. Baselines unable to represent an anchor are identified explicitly; do not attribute an input-information advantage to the statistical model.

At least one baseline's published real-data result must be reproduced before real head-to-head evaluation. Pin software and source commits, use authors' filtering/parameters for reproduction, explain deviations, and require published candidate-effect directions plus count/threshold agreement within an agreed tolerance fixed before the reproduction. A package example alone does not satisfy real-data reproduction.

## Splits and seeds

Seed 20261029 for development, 20261030 for validation, 20261031 for final synthetic evaluation. Split by biological donor, not cells. Gene-based tuning splits must also separate correlated loci/blocks. Freeze model, filtering, penalties, convergence rules and software before a held-out real study is evaluated. Reserve the independent second dataset as confirmation; use discovery data only for development. Never iterate against the final held-out score; if revised, require a fresh untouched confirmation set or label the revision exploratory.

## Simulations

Full factorial or documented balanced subset: donors 10/20/50; cells per donor 20/100/500; coverage 1/3/10/30; BB concentration 5/20/100; donor SD 0/0.4/1; allele-dropout 0/0.1/0.3; reference-logit offset 0/0.25/0.75; ambient fraction 0/0.1/0.3; phase correctness 0.5/0.8/1; effects 0/0.25/0.5/1. Include discrete effects, linear trajectories, nonmonotone trajectories, variance-only changes, skewed capture covariates, unbalanced cell numbers and technical-state confounding. Include generators outside the new model family, e.g. transcription bursts and donor-specific slopes. Test technical-anchor misspecification/uncertainty. Joint-zero total cells are uninformative for a conditional count likelihood; endpoint monoallelic observations are different.

Development smoke runs may be small, use estimated nuisance anchors, and inspect numerical behavior. They are labeled exploratory and cannot establish calibration, FDR, generalization or superiority. Confirmatory simulations require ≥2,000 independent null features/replicates per main calibration stratum, ≥500 alternative features, and ≥200 independent multiple-testing replicates. Fit failure rates and null/alternative convergence are outcomes, never silently excluded. Record process peak RSS with platform units and elapsed seconds; do not infer memory from array size.

## Tests, multiplicity and uncertainty

Primary nominal q=0.05; use BH on valid frequentist differential-ASE p-values on the common eligible feature set. Preserve package-native statistics separately. Report BY sensitivity if arbitrary dependence is material. For the new mixture/penalized model, avoid unvalidated asymptotic chi-square: simulate under each fitted null and refit null/full models at every bootstrap draw, using p=(1+#Tboot≥Tobs)/(B+1). Final B≥9,999; low B is development only. Report Monte Carlo uncertainty and p-value floor; if the minimum possible bootstrap p exceeds the BH threshold, the configuration is unsuitable for discoveries. Calibration remains empirical because a fitted-nuisance parametric bootstrap is not automatically exact.

Confidence intervals: Wilson for type-I error; paired bootstrap across independent genes/blocks and datasets for power differences; donor resampling for real-data replication. A large number of cells does not replace independent donors. PR-AUC/ROC-AUC require known labels; all-null strata have no meaningful ROC/PR. Report empirical false-discovery proportion per simulated experiment and mean FDR with a replicate-level CI, not a single pooled false-positive fraction labeled FDR.

## Success rule, fixed before execution

1. Calibration gate: at α=.05, the new model's type-I Wilson 95% upper bound ≤.065 in every prespecified main null stratum; null QQ plots and bootstrap Monte Carlo uncertainty must be shown. Mean FDR 95% upper bound ≤.065 in the confirmatory mixture experiments. Failure blocks superiority claims regardless of apparent power.
2. Power superiority: paired 95% CI lower bound for new minus **best of all three** baseline powers >0, and point improvement ≥.05 absolute in each of the two independent confirmation studies' truth-supported tasks. Use a nested/resampled maximum of the three baselines, rather than selecting a favorable comparator after inspection. If real truth is only a proxy, describe enrichment/replication, not true power/FDR.
3. Generalization: result persists in predefined coverage/donor downsampling; no material calibration loss. All convergence failures, data eligibility and common-input exclusions must be disclosed. Recovery of an imprinted/X-linked gene validates baseline imbalance, not differential-state ASE unless independent differential evidence exists. Autosomal non-imprinted genes can have real cis-ASE and are not known negatives. Use independently supported nulls or donor-respecting null simulation; within-donor label permutations are valid only when state labels are exchangeable under the null after covariate adjustment.
4. Practicality: report runtime and peak RSS for all methods on identical hardware, threads and feature sets; a speed claim cannot use DAESC R alone while ignoring the existence of its GPU implementation. Million-cell scale is unproven until measured.

Do not declare success from increased discovery counts, self-generated-model-only simulations, unreplicated proxies, numerical unit tests, a single favorable dataset, or missing-baseline results. If access or computation blocks evaluation, report an incomplete study, not a negative scientific result.
