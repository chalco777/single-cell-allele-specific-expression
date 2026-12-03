# H replacement research and implementation evidence, 2026-11-04

The long route refitted H's dynamic-dispersion beta-binomial mixed null in each parametric draw.
One stalled gene was ENSG00000140545 under day0/day3 reads_half and reads_quarter. The same
gene's full-read legacy outcome was unavailable after an invalid null resample. Full-read job
completion therefore did not establish valid inference for that gene.

The selected replacement uses restricted donor-cluster efficient score perturbations, preserving
H's state-dependent dispersion as a nuisance under the no-mean-effect null, common state effects
and heterogeneous donor slopes. Nuisance projection accounts for first-order estimation error;
this is not fixed-nuisance count simulation, and is not claimed an exact finite-sample test.
Kline/Santos provide the clustered score-bootstrap framework without repeated optimizations.
Zhu/Zhang provide variance-component score context and warn about nuisance overdispersion.
Their general results do not automatically establish calibration for this particular H extension.

Validation before production:
- Mathematical mean/variance score derivatives checked against the integrated likelihood.
- Nuisance score sums checked against the observed likelihood gradient including penalties.
- Fixed-draw Monte Carlo reproducibility, resolution and positive-signal behavior tested.
- 3000 independent Gaussian donor-score null samples yielded129rejections atnominal.05 (4.3%).
These are software/development checks, not the confirmatory H gate.
Fresh H confirmation uses seed20261104,132 fixed strata,200 independent families/stratum.
Real H inference remains blocked unless this separate gate passes every original type-I/FDR bound.

Novelty scope:
The dynamic-dispersion mechanism remains distinct within this project's competitor set.
The bootstrap machinery itself is established. ASPEN also models allelic mean and variance
and uses dispersion shrinkage, so dispersion modeling by itself is NOT a defensible claim of
global novelty. In the published ASPEN framework the mean null uses shared dispersion and
its group tests are discrete; H here retains a continuously learned dispersion profile under the
mean null, chromosome-excluded learning and biological-donor hierarchy. This combination
is the proposed distinguishing design; a full prior-art and superiority claim remains unproven.

Primary sources:
- Kline & Santos, author manuscript: https://eml.berkeley.edu/~pkline/papers/ScoreFinal_web.pdf
- Zhu & Zhang, Annals of Statistics2006: https://arxiv.org/pdf/math/0608028
- scDALI2022: https://doi.org/10.1186/s13059-021-02593-8
- ASPEN, published paper: https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013837
