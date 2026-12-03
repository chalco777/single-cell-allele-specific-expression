# v1: donor-integrated ASE with capture-linked excess monoallelic mass

**Status:** research prototype. No verified novelty, baseline superiority, real-data validation, or million-cell scalability. The full README environment/data gates remain unresolved. This version explores a concrete combination beyond the three specified baseline likelihoods; no claim is made that its individual components are new to statistics or ASE.

## Target and observations

Fit a single independently phased SNP/gene at a time. Cell j in donor i supplies ALT molecules yij and total informative molecules nij. A full-rank design X contains an intercept, experimental/technical nuisance columns, cell-type contrasts and/or preselected spline basis columns for continuous state. Define the biological mean before technical mixing as

    bi ~ Normal(0, σdonor²)
    si ∈ {+1, −1}, Pr(si=+1)=qi
    μij = logistic[si (Xij β + bi)].

`qi` is an independently established donor orientation probability in sorted unique donor order, default 1 **as an explicit assumption**. `si` is shared across all that donor's cells, not redrawn independently per cell. It addresses orientation to a common regulatory allele; within-gene SNP phasing and molecule deduplication still require preprocessing. At qi=.5 for every donor, a global β sign reversal is observationally equivalent. Directional interpretation then needs an external sign convention. The prototype does not learn a population mixing weight as DAESC-Mix does.

## Anchored technical observation model

Given independent ambient fractions aij, ambient ALT fractions rij and residual mapping-logit offsets mij:

    uij = (1−aij) μij + aij rij
    pij = logistic[logit(uij) + mij]
    δij = logistic(d0 + d1 cij)
    Yij | nij,bi,si ~ (1−δij) BB(nij, κ pij, κ(1−pij))
                         + δij [(1−pij) point_mass(0) + pij point_mass(nij)].

`cij` is a separately measured/standardized capture-quality covariate, defined without the tested allele ratio. This **capture-linked endpoint component** is the candidate extra component relative to the three baselines. It preserves E[Y|n,b,s]=n p while permitting extra monoallelic observations tied to capture. It does not claim to distinguish technical dropout from real bursting without independent controls. `δ=0` gives the ordinary conditional BB, which remains an ablation/sanity reference rather than a fourth primary comparator.

For n=0, probability of its only outcome y=0 is exactly 1. For n=1, the BB and endpoint components are both Bernoulli(p), so δ and κ are not identifiable. Code refuses to estimate capture-linked dropout unless there are at least 20 n≥3 cells and varying capture. This is a necessary practical gate, not a proof of sufficient identifiability; posterior/likelihood geometry and profile/sensitivity studies remain necessary. The software conditions on total counts and **does not** model a gene's joint-zero expression process.

## Biological meaning and statistical justification

| Parameter/input | Meaning | Justification and restriction |
|---|---|---|
| β0 | Baseline biological log-odds toward common oriented allele | Biological intercept separated from externally anchored technical offset; cannot estimate both freely from the same RNA. |
| βcontext | Cell-type contrasts or coefficients of fixed smooth state bases | Shares signal across related cells; basis/contrast rank checked; spline coefficients are not themselves allele-fraction changes. |
| βnuisance | Prespecified non-target covariate effects | Adjusts known confounding; design must identify context independently. |
| σdonor | Between-individual residual allelic heterogeneity | Shared donor random intercept prevents treating all cells as independent biological replicates. No donor random slope yet. |
| qi / si | Prior probability / latent orientation of donor's alleles | Avoids cancellation when phase is uncertain; qi must come from external evidence or be clearly labeled sensitivity input. |
| κ | Within-cell BB concentration | Intraclass overdispersion ρ=1/(κ+1); larger κ means closer to binomial. This differs from the supplied review's φ=1/κ notation. |
| d0 | Baseline excess monoallelic mass | Separates a point-mass mechanism from continuous BB variability; may be weakly identifiable. |
| d1 | Capture dependence of excess monoallelic mass | Tests whether technical capture explains endpoint frequency; biological interpretation needs an independent validated capture measure. |
| aij,rij | Contamination proportion and ambient allelic pool | A fixed mixture represents allele dilution; default a=0,r=.5 is an assumption. No RNA-only joint estimation. |
| mij | Residual mapping bias on observed logit scale | Independent DNA/remapping controls required; default zero is an assumption. Does not replace WASP/personalized alignment. |
| λ,D | Fixed graph regularization and contrasts among context coefficients | Encourages related groups to share effects, motivated by airpart; does not perform its gene clustering or exact fused partitions. |

## Likelihood, regularization and inference

For donor i, first sum cell log-probabilities at a **shared** random-intercept value for each orientation, integrate the random intercept, then marginalize the donor orientation:

    Li = qi ∫ Normal(b;0,σ²) ∏j f(yij|nij,si=+1,b) db
         + (1−qi) ∫ Normal(b;0,σ²) ∏j f(yij|nij,si=−1,b) db.

The code uses logsumexp and Gauss-Hermite integration with configurable Q nodes. It minimizes

    −Σi log Li + λ Σedges [sqrt((D β)edge² + 10⁻⁸) − 10⁻⁴].

The smooth absolute-value penalty encourages sharing but does not force exact equality. `λ=0` and an empty graph are the default. A graph may encode contrasts of dummy-coded group effects; it is the caller's responsibility to define biologically sensible, identifiable contrasts. A spline basis can be supplied through X; there is no built-in manifold learning, gene clustering or empirical Bayes across genes in v1. Penalties must be selected on training data and held fixed when testing.

Gaussian random intercepts and Bernoulli orientation probabilities define latent priors. Remaining parameters use bounded maximum marginal likelihood, not posterior sampling: β∈[−8,8], log κ∈[−2.3,9.2], log σ∈[−5,1.1], d0∈[−12,3], d1∈[−4,4]. Bounds are numerical safeguards, reported with each fit; a boundary fit is not evidence of precise biological inference. Sigma's positive floor approximates zero variance. Graph regularization can be interpreted as a smooth Laplace-like prior on edge contrasts, but v1 provides no credible intervals.

PyTorch float64 autodiff supplies gradients to SciPy L-BFGS-B, with deterministic multiple starting values. Retain all attempt diagnostics. A fit requires optimizer success, finite objective/parameters and projected-gradient maximum <.01. These conditions do not prove a global optimum. Alternative fits initialize at the embedded null to preserve nesting. Quadrature is fixed rather than adaptive: results must be checked with increasing node counts, especially at high coverage or large donor variance. No model-adequacy gate is inferred from optimizer success.

## Test

For specified context columns, H0 fixes those coefficients at zero; all nuisance parameters are refitted. Statistic T=2(objective_null−objective_full), including the same fixed penalty. This is a penalized improvement statistic, **not** automatically chi-square distributed. Simulate donor effects and shared orientations under fitted H0, retain observed totals/design/anchors, and refit full and null models for every draw. Use p=(1+number(Tbootstrap≥Tobserved))/(B+1). Any failed observed/bootstrap fit produces no p-value; failures are recorded, not dropped. Low-B runs are marked development-only. Even B≥9999 does not prove frequentist calibration; see frozen `benchmarks/PROTOCOL.md`.

This bootstrap conditions on the external anchors as if known. Re-estimation/uncertainty propagation for anchors is not implemented; simulation sensitivity is mandatory before real conclusions. Comparisons with baselines that did not receive equivalent independent information are augmented-input analyses, not equal-information primary results.

## Differences from required baselines

- **scDALI:** explicit donor-shared intercept and orientation plus capture-linked endpoint component; user-supplied finite state design rather than learned cell-state covariance kernel. No claim that scDALI lacks continuous states.
- **airpart:** donor-integrated count likelihood, soft orientation and excess endpoints; optional prespecified coefficient graph encourages related contexts. Does not implement airpart's cross-gene clustering, partition pipeline or EB ratio estimator.
- **DAESC:** adds capture-linked excess endpoint mass, anchored ambient/bias observation model and optional state-graph regularization. Random donor effects and orientation mixtures are inherited ideas, not novel claims; DAESC already accepts continuous state covariates.

## Assumptions and limits

Diploid germline locus, independently justified heterozygosity, correct molecule counts, independent donors, conditionally independent cells given donor/technical structure, correctly measured contexts, and adequate within-donor overlap. No cancer CNV/subclone model; no donor random slopes, genotype-likelihood integration, joint isoform/multilocus likelihood, or across-gene EB. The endpoint model may absorb biology rather than technology. BB concentration, dropout, variance and anchors can be confounded; sufficient coverage and external controls are essential. A scalar `mij` cannot repair arbitrary context-dependent alignment artifacts.

One likelihood evaluation uses O(NQ) time/memory per orientation plus O(IQ) donor sums; total fitting cost multiplies optimizer iterations, starts, genes and bootstrap draws. Python stores full cell×node arrays and has no GPU, sparse feature batching or adaptive quadrature implementation. Scaling to 10⁵–10⁶ cells is unvalidated and likely requires further engineering. No successful real-data benchmark or thorough negative scientific conclusion can be drawn from this prototype alone.

## Minimal usage

**Observed integration limitation (2026-10-29):** `simulations/check_quadrature.py` compares fixed-node likelihoods with a separate SciPy adaptive integral. At generating donor SD .4, 25 cells/donor and coverage setting 30, Q=25 differed by −.0756 log-likelihood units and Q=75 by about −.0000103. At SD .9 and 100 cells/donor, Q=25 differed by −3.374 and Q=75 by +2.521. Increasing to 75 nodes did not establish reliable integration in that stress case. The optimizer can exploit quadrature error. **The current implementation must not be used for scientific inference in this regime.** Adaptive integration or validated higher-order/alternative inference is required before a real-data study. These are numerical diagnostics, not comparisons with the three baselines.

From the project root, using the exported local environment:

```sh
OMP_NUM_THREADS=1 .envs/ase-novel/bin/python -m methods.novel.v1.example
OMP_NUM_THREADS=1 .envs/ase-novel/bin/python -m unittest discover -s methods/novel/v1/tests -v
```

The example is synthetic software verification and reports the bootstrap p-value floor. It is not a package reproduction or a valid three-baseline benchmark.
