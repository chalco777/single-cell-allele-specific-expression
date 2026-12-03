# Modeling allele-specific expression during single-cell differentiation

Adrian Chalco  
Mentors: Dr. Hu Chen and Dr. Zhandong Liu

## Introduction

Two alleles are present in a heterozygous genome, but their contributions to RNA need not be equal. One allele may contribute more strongly, and that balance may change as a cell moves through differentiation. This creates an opportunity to study regulation within an individual: instead of asking only how much a gene is expressed, we can ask when each allele contributes to that expression.

The biological motivation is that regulatory context can modify the consequences of a genetic variant. Studies of allelic expression across tissues and of coding-variant penetrance show why the expression of the remaining allele matters [1,2]. At single-cell resolution, differentiation and immune activation provide settings where allelic contributions can change with cellular state [3,4]. I focus on a concrete question: **which genes change their expected allelic contribution along an independent state variable?**

Single-cell data make this question challenging because regulatory signals arrive together with sampling uncertainty. Reads may be sparse; cells from the same donor share genetic and biological context; donors may differ in response strength and timing; and excess monoallelic observations may reflect capture or transcriptional bursting. A change in variability can also resemble a change in the mean if the observation process is too restrictive. These challenges motivate models that combine useful components of existing approaches [5].

DAESC contributes explicit donor structure and, in its mixture version, a way to represent opposite observed allelic orientations across donors [6]. scDALI tests whether allelic heterogeneity follows cell-state similarity [7]. airpart represents differences among cellular groups and shares information through its modeling framework [8]. Building from these complementary ideas, I developed twelve proposed methods addressing donor responses, shared trajectories, technical variation and uncertainty about response shape.

The analysis proceeds in the same order as the presentation: first assess false detections, then recover known signals, and finally compare candidates in human data. Across the mixed simulation scenarios, O achieved the highest average recovery, while A and I offered competitive combinations of recovery and discovery error. Applying the methods to the same 2,707 human genes produced related but distinct candidate lists, providing a focused starting point for biological follow-up.

## Methods

### Study design and shared observations

I analyzed public allele-specific counts from human iPS cells differentiating towards definitive endoderm [3,9]. Each observation contains an alternative-allele count A and a total informative count D at a heterozygous transcribed SNP. D equals A plus reads assigned to the other allele. These are read-site observations; they are not assumed to be independent UMI molecules or phased gene-wide haplotype counts.

The source count tables were intersected with the published cell metadata. The processed dataset contains 30,474 cells from 104 biological donors. Multiple lines belonging to the same biological donor were grouped for dependence modeling and donor splits. Eight hundred thirty source cells without filtered metadata were excluded. SNP coordinates use GRCh37.

SNPs were mapped to unambiguous genes using GENCODE v44 lifted to GRCh37 and filtered to ENCODE 75-mer mappability equal to one. One representative SNP per gene was selected using coverage, prioritizing sites that satisfied the donor criteria, with total coverage and SNP identifier resolving the remaining order. This selection did not use a differential-ASE p-value. The resulting gene table contained 9,530 genes with an informative representative SNP.

A shared RNA-based genotype screen removed gene–donor combinations whose all-day pseudobulk ALT fraction was below 0.02 or above 0.98. This follows the published DAESC screening rationale; it is a surrogate for genotype quality and can also remove genuine extreme imbalance. For eligibility, a gene needed at least 20 donors with at least ten positive-total cells in each of day0 and day3 and at least 100 combined informative reads per qualifying donor, together with at least 1,000 total informative reads. Donors included for a gene had observations in both endpoint days. The resulting **2,707-gene universe** was fixed for all methods.

The final presentation emphasizes the continuous pseudotime analysis across all four differentiation days. Published pseudotime was scaled to [0,1]; the day0/day3 contrast was retained separately as a secondary analysis. The primary input contains all 30,474 metadata-matched cells, with zero counts where a gene–cell combination is unavailable. Such observations contribute no conditional allelic information.

### The count model and the biological question

For gene g and cell i belonging to donor d(i), a basic donor-aware model is:

```text
eta_i = alpha + b_d(i) + f(t_i)
mu_i = logistic(eta_i)
b_d ~ Normal(0, sigma_b^2)
p_i | mu_i, kappa ~ Beta(kappa*mu_i, kappa*(1-mu_i))
A_i | D_i, p_i ~ Binomial(D_i, p_i)
```

Integrating out p gives a beta-binomial distribution for A conditional on D. Alpha describes baseline allelic contribution, b describes a donor-specific shift, and f(t) describes the change with cellular state. The precision kappa controls extra cell-to-cell variation: larger kappa keeps probabilities closer to mu. In particular, Var(p) = mu(1−mu)/(kappa+1), and Var(A|D) = D mu(1−mu)[1+(D−1)/(kappa+1)]. Thus the model allows more variation than a binomial with one fixed probability.

The target is a **state-dependent mean contribution**, including structured donor-dependent responses. A persistent 80/20 ratio can be biologically interesting while remaining constant with state. Conversely, a movement from 50/50 to 80/20 represents the type of dynamic signal sought here. The primary null removes the state-related mean response while retaining baseline imbalance and nuisance variation. Purely changing dispersion remains a null case for this question.

The total D is conditioned on when fitting the allelic model. Poisson sampling of D is part of the simulation design described below, rather than an extra fitted Poisson layer in DAESC or the proposed conditional models.

### Existing methods and their implementations

Seven comparator variants were run on shared counts and donor/state metadata.

| Comparator | State representation | Donor treatment and test |
| --- | --- | --- |
| DAESC-BB linear | Intercept and pseudotime | Native donor random-intercept beta-binomial likelihood-ratio test |
| DAESC-BB spline | Intercept and natural spline with 3 df | Same native test with a curved mean response |
| DAESC-Mix linear | Intercept and pseudotime | Native mixture likelihood-ratio test with latent donor orientation |
| DAESC-Mix spline | Intercept and natural spline with 3 df | Same mixture framework with a curved response |
| scDALI linear | Pseudotime as a one-column state basis | scDALI-Het with reference-coded donor covariates |
| scDALI RBF | Ten Gaussian state features of width 0.2 | scDALI-Het with a smooth local similarity kernel and donor covariates |
| airpart day | Differentiation day as a discrete group | Native no-partition differential test with donor covariates |

DAESC models were called with 200 iterations, two Laplace iterations, three quadrature nodes, BFGS optimization and convergence tolerance 1e−8. Their null design contained an intercept; their alternative design added the relevant state terms. DAESC-Mix includes a latent sign per donor, so an underlying regulatory response can appear in opposite observed REF/ALT directions. Its target is therefore broader than a common signed ALT slope.

The scDALI implementation used its native heterogeneity test. Its state matrix was either t or ten Gaussian basis functions centered uniformly from zero to one. This RBF representation and DAESC's natural spline both accommodate curved responses, but use different constructions. Counts remained unphased observed ALT counts, rather than a reconstruction of the original phased scDALI study.

airpart used day groups and a donor term with `nogroup=TRUE` and `DAItest=TRUE`. Its native covariate path required the local compatibility function in `methods/baselines/airpart_compat.R`, which repairs vector conditions and matrix dimensions while retaining the native fitting/test calculations. This comparator evaluates grouped day differences rather than exactly the same continuous hypothesis. Native warnings and unavailable outputs were retained in the result tables.

### Proposed methods and their statistical roles

The twelve methods share a beta-binomial donor framework and extend different aspects of the response or observation process. Their model names identify mechanisms; the primary implementation generally evaluates score evidence under a fitted null rather than fitting every alternative parameter.

| Method | Modeling choice | What it contributes |
| --- | --- | --- |
| A | Smooth response plus heterogeneous donor slopes | A foundation for shared changes with different response strengths |
| B | Sparse responding-donor component | Sensitivity when only a subset of donors responds |
| C | Donor timing and speed from total expression | Alignment of donors progressing through differentiation differently |
| D | Trajectory shapes learned from other genes | Sharing information about recurring response patterns |
| E | Shared donor factors interacting with state | Structured variation in donor responses across genes |
| F | Weights for regional allelic abnormalities | Reduced influence from broad donor-region anomalies |
| H | State-dependent beta-binomial precision | Distinguishing changes in mean from changes in noise |
| I | Capture-linked excess at monoallelic endpoints | Representing extra all-REF or all-ALT observations |
| J | Temporal contrasts at multiple scales | Detection of local, transient and abrupt responses |
| M | State similarity learned across genes | Adaptation to shorter or longer response timescales |
| N | Fused neighboring temporal regimes | Detection of stable stages separated by shifts |
| O | Combined evidence from four response families | Recovery when the response shape is unknown |

For A, the state basis in the implemented code is a centered global cubic polynomial, with columns t, t² and t³, together with evidence for heterogeneous donor slopes. This produces a smooth nonlinear response on the log-odds scale. It differs from the piecewise natural spline used by DAESC. The donor-slope component allows response strengths to vary, including patterns that partly cancel in the population average.

B evaluates a frozen variance grid for a local sparse-mixture score. C derives donor clocks from total-expression features. D compares learned trajectory templates, and E incorporates learned donor factors. Their shared learning uses training donors and excludes the target chromosome. Penetrance, module assignments and alternative trajectory coefficients are biological motivations, not automatically identifiable parameter estimates from a null-only test.

F applies donor-region weights based on broad RNA allelic patterns. These weights summarize regional abnormality evidence rather than DNA-confirmed copy-number changes. The saved held-out evaluation of F includes transductive regional information, so that row is interpreted separately from strictly independent donor validation.

H allows log(kappa_i) = k + lambda h(t_i), where the dispersion profile h is learned outside the target chromosome. The current revision is `H-dynamic-dispersion-cluster-score-v1`, stored as `H_score_v1`. It fits the observed dynamic-dispersion null once and evaluates donor-level efficient scores using a Mammen multiplier bootstrap [12]. One multiplier per biological donor is shared across all components. Nuisance sensitivities are projected out using local derivatives, with active box-boundary coordinates held fixed. The statistic combines absolute studentized common-mean components with a positive heterogeneous-slope component. Real-gene inference uses 99,999 draws, with p = (1 + exceedances)/(B + 1). This is an asymptotic cluster-score approximation whose finite-donor behavior is assessed in simulation.

I adds endpoint probability delta_i = logistic(d0 + d1 capture_i). Its observation distribution is:

```text
P(A=a | D, mu) =
  (1-delta_i) * BB(a; D, mu, kappa)
  + delta_i*(1-mu) * 1[a=0]
  + delta_i*mu     * 1[a=D]
```

This increases the probability of monoallelic observations while preserving E(A|D) = D mu. Capture is derived from standardized negative log10 ERCC counts. The component represents excess endpoints without assigning every endpoint to a proven technical cause; capture and bursting can produce similar observations.

J uses multiscale Haar contrasts and an ancestor-path score. Its active fast revision uses a prespecified, level-balanced weighted Bonferroni calculation. M constructs a learned state representation and evaluates a variance-component score. N solves a local quadratic fused-lasso problem over neighboring state bins, evaluating a fixed penalty grid and including the selection within its calibration procedure.

O combines four tests: a linear response, a smooth cubic response, a kernel response and heterogeneous donor responses. Its active fast implementation uses equal-weight ACAT [13]:

```text
T = mean_k tan[pi*(1/2-p_k)]
p_O = 1/2 - arctan(T)/pi
```

The four component tests provide several ways to detect a gene when its response shape is unknown. O adds a testing strategy rather than a new biological mechanism. The final fast implementation uses an analytic reference, so its component approximations and dependence are evaluated empirically; the earlier planned outer resampling is preserved in the historical protocol rather than assumed to have occurred in this revision.

### Null fitting, integration and calibration

Proposed-method null fits use float64 beta-binomial likelihoods with Gaussian donor random intercepts. Coverage-dependent empirical-Bayes priors regularize log precision and log donor variance using other chromosomes. The objective combines the donor marginal log likelihood with those priors.

Adaptive Gaussian quadrature centers nodes near each donor's posterior mode. Fits begin with 15 nodes and are checked against 35 nodes. If the absolute log-likelihood difference exceeds 0.01, the implementation refits at 35 nodes and checks against 65. Numerical acceptance also requires optimizer success and a projected maximum gradient no greater than 0.01. These checks respond directly to the fixed-node integration limitations identified during v1 development.

Scores use posterior donor moments, retaining uncertainty in the random intercept. For state design Z and cell log-likelihood derivatives s and h, a donor contributes U_d = E(Z′ s|A) to the mean score. A heterogeneous-slope score uses the corresponding second moment and curvature. Analytic routes project nuisance information and use chi-square or weighted chi-square references, with Davies calculations where required.

Other routes use within-donor state permutation or null resampling, according to the saved method configuration. State permutations are shared at the full-cell level before gene masking. Sequential routes retain their prespecified terminal rule; they do not treat an arbitrary interrupted simulation as a final p-value. State-dependent capture or dispersion can violate unrestricted exchangeability, motivating H's specialized inference and explicit stress evaluation.

Chromosome exclusion, donor splitting, source hashes and separate training artifacts limit reuse of target outcomes during learning. No universal calibration label replaces the empirical rates: results are assessed by mechanism, depth, numerical availability and uncertainty.

### Simulations with known truth

The comparison contains 18 generators at nominal coverages 3, 10 and 30, giving 54 scenarios. Each synthetic feature contains 20 donors with 25 cells each. State is evenly spaced over [0,1] within donor; a standard-normal capture covariate modifies expected coverage. For each feature:

```text
D_i ~ Poisson(coverage * exp(-0.15*capture_i))
b_d ~ Normal(0, 0.4^2)
eta_i = 0.1 + b_d(i) + effect * amplitude_d(i) * shape(t_i)
mu_i = logistic(eta_i)
p_i ~ Beta(kappa_i*mu_i, kappa_i*(1-mu_i))
A_i ~ Binomial(D_i, p_i)
```

The basic precision is 20. Generator-specific choices vary temporal shape, donor orientation/amplitude, clock shifts, factors, regional abnormalities, dispersion and endpoint excess. Effects are 0, 0.25, 0.5 or 0.8 on the log-odds scale. Optional endpoint replacement preserves the expected allelic fraction.

Each mixed scenario contains 200 testing families, with ten null and three alternative features per family. The three alternatives represent the three nonzero effect sizes. Thus each mixed scenario contains 2,000 null and 600 alternative features. `variance_only` and `capture_confounded` contain 13 null features per family instead. The 18 generators are project implementations inspired by modeling mechanisms.

Thirteen labels share the same basic null distribution because their differences disappear when the generating effect is zero. Together with static donor abnormality, changing dispersion, capture-linked endpoints and state-linked endpoints, this yields **five distinct null mechanisms**. Calibration aggregation balances these mechanisms and depths rather than treating repeated basic-null labels as different laws.

The main final comparison uses shared simulated counts with seed 20261102 for all 19 methods, including the active H score revision. H also has a separate fresh-count confirmation with seed 20261104. The manuscript's main tables use the shared-count results to keep the comparison aligned. Synthetic training panels contain independently generated features and are separate from the tested feature outcomes.

### Performance measures and statistical uncertainty

Type-I error is the fraction of null features rejected at a raw p-value threshold of 0.05. Numerical availability is reported separately. The overview uses all attempted nulls in its denominator, while the mechanism heatmap uses valid outputs. A pessimistic invalid-as-rejection calculation is a sensitivity analysis, rather than the observed false-positive rate.

Within each 13-feature family, Benjamini–Hochberg (BH) at q = 0.05 defines selected features [10]. Unavailable tests receive p = 1. Power is TP/(TP+FN); an unavailable signal remains a missed signal. The false-discovery proportion is FP/max(R,1), and family FDR is its average across families. This measures the simulated testing-family setting.

The power-versus-FDR comparison averages the same 48 mixed scenarios: 16 signal-bearing generators at three depths. The two all-null stress generators are retained in the full 54-scenario FDR evaluation. Because training and metadata are shared across some scenarios with the same family index, uncertainty resamples the **200 family indices jointly** across methods, generators and depths. The displayed power intervals use 5,000 such block-bootstrap draws and percentile limits. Paired and simultaneous comparison tables are retained with the audits.

Precision–recall curves vary a raw p-value threshold. At each depth, 9,600 alternative and 32,000 null features are pooled across the 16 mixed generators. Ties enter together; unavailable outputs receive p = 1. The positive fraction is 3/13, or 23.08%. Average precision is calculated from the full saved threshold union, while curves are subsampled for display. A curve's precision at one threshold and BH's expected FDR target are different summaries.

### Human candidates, read depth and donor replication

For every method and analysis view, BH correction uses the fixed 2,707-gene universe, assigning p = 1 to unavailable genes. Benjamini–Yekutieli correction is retained as a dependence sensitivity [11]. Genes with usable p-values and BH q no greater than 0.05 are described as candidates.

Candidate-list overlap uses Jaccard = intersection/union. The exclusive fraction counts candidates absent from every other method's list; the shared fraction counts those present in at least one additional list. All nineteen lists contribute even when a presentation panel displays a subset of methods.

Depth sensitivity independently thins ALT and other-allele counts at probabilities 0.5 and 0.25. Eligibility is recomputed. Candidate retention keeps the original full-depth candidate count as its denominator, and usable-p availability keeps all 2,707 genes in its denominator.

The original donor split contains 72 training and 32 held-out donors. Replication starts with candidates selected in training, intersects them with evaluable held-out genes, and applies BH within that selected evaluable set. Results report both replicated/evaluable and replicated/all-training-candidates. This saved criterion tests renewed significance; it does not require concordant effect direction. These analyses complement candidate agreement by showing how the evidence behaves under reduced information and donor separation.

## Results

### Combining response forms improved recovery

O recovered **62.56%** of true signals across the 48 mixed scenarios, the highest average recall among the nineteen tested variants. Its mean family FDR was **4.20%**, compared with **61.39% recall and 9.15% FDR** for DAESC-Mix spline. In this benchmark, O therefore gained 1.17 percentage points of recall while reducing mean discovery error by 4.95 percentage points. This is the main benefit of giving a gene several response forms through which to contribute evidence.

A provided a strong, consistent foundation: **58.82% recall and 3.74% mean FDR**. I was similarly competitive at **58.44% recall and 4.03% FDR**. These results support the value of combining donor-dependent responses with a flexible count model, and make A and I useful points of comparison when considering additional complexity.

**Table 1. Signal recovery and discovery error across the same 48 mixed simulation scenarios.** Values are percentages; intervals are joint family-index bootstrap intervals for mean recall. The complete nineteen-method table is available in the accompanying results.

| Method | Mean recall | Recall 95% interval | Mean family FDR |
| --- | --- | --- | --- |
| O | 62.56 | 62.14–62.99 | 4.20 |
| DAESC-Mix spline | 61.39 | 60.99–61.81 | 9.15 |
| A | 58.82 | 58.42–59.21 | 3.74 |
| I | 58.44 | 58.05–58.83 | 4.03 |
| scDALI RBF | 57.88 | 57.53–58.22 | 4.52 |
| H | 41.50 | 41.10–41.89 | 1.16 |

![Figure 1. Signal recovery and discovery error](../../figures/calibracion_20261108/05_power_vs_fdr.png)

**Figure 1. Recovery and discovery error across mixed scenarios.** Higher values recover more true signals; lower horizontal values indicate less mean discovery error. The same 48 mixed scenarios contribute to both axes. The full scenario analysis distinguishes average behavior from technical-stress sensitivity.

### Calibration identifies where each component helps

O's basic-null rejection rate was **5.02%**, close to the nominal 5% level, and increased to **7.27%** across stress mechanisms. DAESC-Mix spline moved from **8.79%** to **12.66%**. A broader response strategy thus achieved favorable recovery while keeping lower average error than this high-recall comparator.

H illustrates the contribution of explicitly modeling changing variability. On the shared-count comparison, its basic and stress rejection rates were **4.52%** and **4.59%**, respectively. Its lower mean family FDR accompanied lower recall, identifying a useful trade-off between protection against noise and signal recovery. The separate fresh-count confirmation showed similarly near-nominal rejection rates.

![Figure 2. Null calibration](../../figures/calibracion_20261108/01_resumen_calibracion.png)

**Figure 2. Type-I error in basic and stress conditions.** Points and intervals summarize recorded null rejections using 200 shared family-index blocks. H denotes the current score-bootstrap revision.

The mechanism analysis gives a practical direction for further improvement. O's mean FDR across all 54 scenarios was 4.83%, while its largest scenario estimate was 30.5% under the all-null, state-linked capture stress at depth 30. This isolates capture-related observation structure as a productive next target. The successful average recovery of O can therefore guide development of an omnibus method that also draws on the capture component explored by I.

### Greater depth strengthens signal ranking

Precision–recall analysis showed clearer separation of true signals as coverage increased. O had average precision **0.766** at coverage 3 and **0.861** at coverage 10, leading the comparison at both depths. At coverage 30, I reached **0.886**, A **0.876** and O **0.874**, showing that these approaches all provide strong ranking when more informative reads are available.

H also improved substantially, from **0.696** to **0.825** to **0.880** across the three depths. Its strong ranking at higher coverage, despite lower BH recall, helps explain how conservatism at a particular selection rule can coexist with useful prioritization.

![Figure 3. Precision and recall across depth](../../figures/calibracion_20261108/06_precision_recall_by_depth.png)

**Figure 3. Precision–recall across nominal coverage.** Each curve pools the same 16 mixed generators. Curves vary the selection threshold; the horizontal reference is the 23.08% positive fraction. These results describe ranking across thresholds rather than a guarantee of precision at BH q = 0.05.

### Human data recover a substantial shared candidate signal

Applying the methods to the same 2,707 genes identified **402 candidates with O, 374 with A and 325 with I**. E identified 447, while DAESC-Mix identified 387 with the linear and 445 with the spline representation. H and D produced more focused lists of 20 and 83 genes. The common gene universe makes these differences interpretable as consequences of the modeling and testing choices.

![Figure 4. Candidate yield and overlap in Cuomo](../../figures/cuomo_20261105/01_candidate_yield_and_overlap.png)

**Figure 4. Human candidates and overlap.** Candidate counts use BH q ≤ 0.05 within the fixed 2,707-gene universe. The matrix summarizes Jaccard agreement among methods on the same data.

O and A showed substantial agreement, with a Jaccard index of approximately **0.79**. A and E shared **342 genes** from a union of 479, giving Jaccard **0.714**. All of A's candidates were shared with at least one other method, and approximately **98.8%** of O's candidates were shared. The proposed methods thus recover a substantial common signal while allowing additional response forms to contribute candidates.

H's twenty candidates were also candidates of A, E, DAESC-BB linear and scDALI linear. Its small Jaccard values with larger lists therefore reflect list size as well as membership. The overlap analysis helps identify both consistently prioritized genes and distinct candidates for closer biological investigation.

### Reduced-depth and donor analyses guide follow-up

For A, **200 of 374 candidates (53.5%)** remained selected after retaining half the reads, and **93 (24.9%)** remained at one-quarter depth. Usable p-values remained available for 2,379 and 1,591 genes, respectively. This quantifies how information loss affects candidate recovery and provides a practical view of the value of deeper allelic coverage.

Among A's 97 training candidates, seven were evaluable in the held-out data and **six of those seven were significant again**. This encouraging recurrence within the evaluable subset is a starting point for targeted validation. Only seventeen genes in the full held-out universe passed the saved eligibility criteria, so the same result is also reported as six of all 97 training candidates. Keeping both denominators makes the available replication evidence useful without confusing limited evaluability with a biological absence of signal.

Native numerical warnings were retained rather than hidden: 497 airpart gene rows and approximately 2,626–2,655 rows per DAESC variant contained warnings. A numerical p-value can remain usable despite a warning; the stored diagnostics allow follow-up on individual candidate fits. The result set provides both prioritized genes and the information needed to inspect their support.

## Discussion

The main contribution of this project is a concrete improvement in the balance between signal recovery and discovery error within the tested benchmark. O achieved the highest average recall by combining response forms, while retaining a mean family FDR below 5% across the mixed scenarios. This supports the central idea behind the analysis: when the shape of an allelic response is unknown, a gene benefits from several opportunities to show evidence of change.

A is an especially useful result because it establishes a strong foundation with relatively direct biological interpretation. Its smooth response and donor heterogeneity recovered almost 59% of signals with 3.74% mean family FDR. That combination makes A valuable both as an analysis strategy and as a reference for deciding which extensions improve detection. I's competitive performance suggests that representing excess monoallelic observations is another worthwhile direction, particularly when capture and read availability complicate the observed allelic ratio.

These findings also clarify how the components could work together. O addresses uncertainty about response shape; I addresses a feature of the observation process; H separates changing variability from changing mean contribution. Their strengths suggest a focused next step: test whether an omnibus strategy built on a richer observation model preserves O's recovery while improving robustness under capture-related stress. That proposal follows directly from the comparison, rather than adding complexity without an identified purpose.

The human analysis strengthens the practical value of this framework. O, A and I recover substantial candidate sets within a shared gene universe, and much of that signal is also prioritized by other methods. Strong agreement between A and O is consistent with their shared foundation, while distinct candidates identify where added flexibility changes the result. Those genes offer a manageable route from method development to biological investigation: inspect their allelic trajectories, donor support, capture patterns and fit diagnostics, then evaluate selected examples in independent data.

The depth and donor analyses help prioritize that work. Candidate retention decreases as reads are removed, giving a direct indication of information requirements. Renewed significance for six of seven evaluable A training candidates is promising and motivates follow-up with more informative donors or less restrictive, independently specified validation designs. The current held-out eligibility bottleneck defines what additional data would be most valuable.

Several features determine the scope of these conclusions. Simulations provide known truth under the mechanisms studied, and their family FDR concerns small thirteen-feature testing families. Human analyses use one cohort and unphased observed ALT counts, with RNA-based genotype screening. Candidate overlap measures agreement, while independent biological evidence is needed to establish accuracy. Shared training/metadata also require family-aware uncertainty. These conditions guide the next validation stage and help preserve the meaning of the gains already observed.

Overall, the results favor a constructive path forward: retain A as a strong donor-aware foundation, use O to accommodate diverse response shapes, investigate I's observation model within that framework, and validate prioritized human trajectories in independent biological data. The project provides the implemented models, shared inputs, diagnostic tables and reproducible workflow needed to pursue that next stage.

## References

1. Castel SE et al. Modified penetrance of coding variants by cis-regulatory variation contributes to disease risk. Nature Genetics (2018). https://doi.org/10.1038/s41588-018-0192-y
2. Castel SE et al. A vast resource of allelic expression data spanning human tissues. Genome Biology (2020). https://doi.org/10.1186/s13059-020-02122-z
3. Cuomo ASE et al. Single-cell RNA-sequencing of differentiating iPS cells reveals dynamic genetic effects on gene expression. Nature Communications 11, 810 (2020). https://doi.org/10.1038/s41467-020-14457-z
4. Gutierrez-Arcelus M et al. Allele-specific expression changes dynamically during T cell activation in HLA and other autoimmune loci. Nature Genetics (2020). https://doi.org/10.1038/s41588-020-0579-4
5. Qi G, Battle A. Computational methods for allele-specific expression in single cells. Trends in Genetics 40, 939–949 (2024). https://doi.org/10.1016/j.tig.2024.07.003
6. Qi G et al. Single-cell allele-specific expression analysis reveals dynamic and cell-type-specific regulatory effects. Nature Communications 14, 6317 (2023). https://doi.org/10.1038/s41467-023-42016-9
7. Heinen T et al. scDALI: Modeling allelic heterogeneity in single cells reveals context-specific genetic regulation. Genome Biology 23, 8 (2022). https://doi.org/10.1186/s13059-021-02593-8
8. Mu W et al. Airpart: interpretable statistical models for analyzing allelic imbalance in single-cell datasets. Bioinformatics (2022). https://doi.org/10.1093/bioinformatics/btac212
9. Cuomo ASE. Single-cell RNA-sequencing of iPS cells differentiating towards definitive endoderm. Zenodo record 3625024. https://zenodo.org/records/3625024
10. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. JRSS B 57, 289–300 (1995). https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
11. Benjamini Y, Yekutieli D. The control of the false discovery rate in multiple testing under dependency. Annals of Statistics 29, 1165–1188 (2001). https://doi.org/10.1214/aos/1013699998
12. Kline P, Santos A. A score based approach to wild bootstrap inference. Journal of Econometric Methods (2012). https://eml.berkeley.edu/~pkline/papers/ScoreFinal_web.pdf
13. Liu Y, Xie J. Cauchy combination test: a powerful test with analytic p-value calculation under arbitrary dependency structures. JASA (2020). https://doi.org/10.1080/01621459.2018.1554485
