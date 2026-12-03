# H dynamic-dispersion score-bootstrap revision, 2026-11-04

User-directed retirement of every gene-level parametric bootstrap with repeated null refits.
This amendment supersedes the H refit-fallback requirement for this separately identified revision.
The frozen original method files, protocol and all prior outcomes remain unchanged.

## Scientific target and preserved differentiation

H0: allelic mean has no within-donor state effect. State-dependent beta-binomial precision remains
log(kappa_gj)=k_g+lambda_g*d(t_j), with d learned from other chromosomes and lambda fitted
under the observed-data null. Random donor intercepts, chromosome-excluded EB priors and
the fixed gene universe remain. The alternatives include a common identifiable cubic state basis
and a heterogeneous donor linear slope. A state-varying dispersion alone is NOT a discovery.
This retains H's differentiating mechanism relative to the other implemented competitors;
the score-bootstrap technique itself is established, not claimed as a new statistical invention.

## Replacement inference, frozen before fresh confirmation

Fit the observed H null once. Existing converged observed-data null fits may be reused ONLY with
matching input, artifact and frozen source provenance; no simulated-data nuisance fit is reused.
Derive donor contributions to the common mean score and to the random-slope variance score:
U_i=E[z_i' s_i | y_i], V_i=0.5 E[(z_linear,i' s_i)^2+sum(z_linear,ij^2*h_ij)|y_i].
Retain identifiable mean directions by SVD. Freeze the observed state basis during differentiation.
Compute target/nuisance sensitivities by centered finite differences (relative step 1e-4).
Project target donor scores by the nuisance sensitivity, retaining EB penalty curvature.
Coordinates on active nuisance box faces are held at that face in this local approximation;
this boundary treatment is explicitly approximate and must pass the same calibration.

Use max absolute studentized common-mean component and positive studentized variance component
as one omnibus statistic. For each bootstrap draw use one Mammen multiplier per biological donor,
shared across every component. Perturb raw restricted-null efficient scores; center covariances
AFTER perturbation. Do not center the restricted scores before perturbation. Bootstrap nuisance
parameters by this score linearization, never by simulating counts and reoptimizing.
The multiplier reference is asymptotic in independent donors, not an exact count-randomization test.
Do not silently replace it by the failed analytic reference or add a full-refit fallback.

Fixed B=99999 for all real genes, B=9999 for confirmation. Return (1+exceedances)/(B+1), conservative
ties, Monte Carlo intervals and floor. No data-dependent truncation or reduction of B.
180-second wall budget per observed-gene computation. Numerical failure, unidentified score,
or timeout yields an explicitly unavailable p-value (p=1 in the full-universe BH denominator);
never restart until favorable and never label an unavailable gene as non-significant evidence.
The method returns terminal values only; a timeout does not return a partial Monte Carlo estimate.

## Validation

Development uses independent 20261103 namespaces and targets the previously stalled real gene.
Fresh confirmation test counts use seed20261104 and a namespace separate from all legacy tests.
Chromosome-excluded synthetic training artifacts from seed20261102 are frozen and independent
of these fresh test outcomes; only this independent training is reused, never legacy calibration
test counts or their null fits. Shared metadata remain conditioned on the frozen design.

Main design: all18 registered generators, coverage3/10/30, continuous and binary0/1 states,
20donors x25cells. Additional stresses: donors10/50, coverage3/30, both state designs, generators
H, variance_only and capture_confounded. Total132 fixed strata. Each uses200 independent13-gene
families (10null+3alternatives; allnull for variance_only/capture_confounded), minimum2000nulls.
Use exactly the same method and numerical routing as real data, without full-refit draws.

Unchanged hard thresholds in EVERY stratum:
- Wilson95% upper for type-I at nominal.05 <=.065, including invalid nulls as rejections.
- Family-FDR bootstrap95% upper <=.065;2000 family draws and upper.975 quantile.
- Invalid nulls also treated as rejections in the worst-case family-FDR sensitivity.
All132 strata must be complete and pass before interpretation. A failed/incomplete revision remains
unvalidated; thresholds are never relaxed. Fresh confirmation is not reused for further tuning.

BHq=.05 and BY sensitivity retain2707 genes per real case. New real output uses models/H_score_v1;
legacy H is preserved separately and superseded in the active summary. Apply one coherent H
revision across both full benchmarks and all8 sensitivity views, so its gate never validates a
data-dependent mixture with the old failed analytic route.
No superiority claim: native baselines have not been refitted on these fresh confirmation counts.
Published methodology and this project's empirical validation are separate forms of evidence.

## Sources

- Kline & Santos (2012), A Score Based Approach to Wild Bootstrap Inference.
  Author manuscript: https://eml.berkeley.edu/~pkline/papers/ScoreFinal_web.pdf
  Sections4 and7: score perturbations, cluster LM tests, nuisance adjustment; no bootstrap refits.
- Zhu & Zhang (2006), Generalized score test of homogeneity for mixed effects models.
  https://arxiv.org/pdf/math/0608028 ; DOI10.1214/009053606000000380.
  Variance-component score construction and resampling, including nuisance overdispersion limits.
- scDALI original paper: https://doi.org/10.1186/s13059-021-02593-8 .
  Score inference is established; H's contribution here is explicit state-dependent dispersion,
  independent learned dispersion profiles and donor hierarchy, not score testing itself.
