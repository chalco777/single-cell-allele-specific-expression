# Common allele-count input contract

Use one row per gene (or separately declared SNP) × cell in a tab-separated table:

`feature_id, cell_id, donor_id, group, state, alt, total`

`alt` and `total` are nonnegative integers, `alt <= total`. `state` is an independently derived numeric context if available; `group` is an independent categorical context for the primary comparison. `cell_id` is globally unique or deterministically prefixed by donor. All repeated rows for one cell must agree on donor/group/state. Each feature/cell pair occurs once. Missing observations are distinct from observed zeros. Never fabricate biological donors or split a donor's cells between development and held-out donor sets.

Sidecar metadata must give the genome assembly, feature/SNP coordinates, counting/deduplication method, reference/effect allele meaning, heterozygous genotype evidence, within-gene phase and cross-donor orientation provenance, and any independent technical anchors. Optional per-cell `ambient_fraction`, `ambient_alt`, `bias_logit`, `capture` and donor `phase_prob` are prototype inputs only; primary equal-information comparisons must disclose their source/availability to every method. Default zero bias/ambient or certain phase is an assumption, not an estimate.

Novel-model per-feature arrays: allele/total vectors, donor labels, an explicit full-rank numerical design matrix with intercept/nuisance/context columns, and tested-column indices. The user constructs cell-type contrasts or continuous bases without using allele ratios. Group and smooth terms must be identifiable (no duplicate intercept or smooth/group columns); the model rejects rank-deficient designs.

scDALI consumes cell×feature allele/total matrices with matching state representation and donor-adjusted nuisance covariates. airpart consumes feature×cell assays `a1=alt`, `a2=total-alt` in SingleCellExperiment with discrete `x`; donor adjustment must be verified in the actual installed version. DAESC uses per-feature `y`, `n`, `subj`, full/null numerical design matrices. The wrapper implementation is not complete until authors' packages can actually run and their outputs have been validated. Never reshape total-expression-only matrices into purported allele counts.
