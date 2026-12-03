# Methods in the supplied review

Source: Qi & Battle, *Trends in Genetics* 40, 939–949 (2024), DOI [10.1016/j.tig.2024.07.003](https://doi.org/10.1016/j.tig.2024.07.003), supplied `nihms-2011184-2.pdf`, all 18 pages read; extracted in `methods_paper.txt`.
The review is a synthesis, not a new comprehensive head-to-head benchmark. “Not reported” below means the review supplies no quantitative failure/runtime evidence. Weaknesses marked “inference” are consequences of the stated model, not reported experimental findings. These entries do not add primary comparators.

## scDALI — primary baseline (pp. 4–7, Table 1)
- Likelihood: beta-binomial ALT counts conditional on total; logit mean = intercept + covariates + Gaussian cell-state random effect.
- State covariance: σ²EEᵀ; E can encode discrete groups, expression embeddings, or developmental time; dispersion handles extra-binomial variation.
- Inputs: matched allele/total cell-by-feature matrices, covariates, E; outputs: homogeneous, heterogeneous, joint ASE tests and allelic estimates.
- Tests: intercept zero, variance component zero, or both; score-test implementation must be checked against original software before execution.
- Strengths: flexible continuous states; avoids arbitrary state discretization; overdispersion modeled.
- Weaknesses: donor effects require explicit adjustment; unknown regulatory-to-transcribed-variant phase can cancel cross-donor signals.
- Mapping bias, uncertain genotype, ambient contamination and allele dropout are not separate parameters (inference); low totals limit information.
- Reported comparison: airpart estimated ratios more accurately in discrete-group simulations; differential detection rates were similar; technical embeddings can confound biological interpretation.
- Scalability: cell-state covariance is structured; no numerical runtime or complexity benchmark is supplied by this review.

## airpart — primary baseline (pp. 5–7, Table 1)
- Pipeline: gene clustering by Gaussian mixture/hierarchical clustering → cell-type partitioning → gene-specific ratio/credible intervals.
- Partition model: binomial logit regression with generalized fused-lasso penalty; optional Wilcoxon-based partitioning under strong overdispersion.
- Estimation: fixed-effects beta-binomial; empirical-Bayes shrinkage of cell-type effects and dispersion; covariates can adjust donor IDs.
- Inputs: allele/total counts and discrete group labels/covariates; outputs: gene clusters, group partitions, shrunken ratios and intervals.
- Tests: differential-ASE testing is available; the review does not specify the software statistic; verify the original vignette rather than invent it.
- Strengths: borrows across genes/groups; interpretable partitions reduce the multiple-comparison burden; improved ratio estimation in cited simulations.
- Weaknesses: multiple modeling/selection steps need care; no donor random effects or latent regulatory haplotype alignment in this description.
- Primary workflow uses discrete groups; the current manual also supports smooth continuous-axis formulas via `ns`. Selection uncertainty/sparse groups require validation; mapping/ambient/dropout are not separate components.
- Reported failures: complexity requires statistical expertise; donor fixed effects cannot identify between-donor case-control effects; no quantitative failures/runtime in the review.

## DAESC-BB / DAESC-Mix — primary baseline (pp. 5–7, Table 1)
- BB: conditional beta-binomial with logit μij = α + xijᵀβ + ai, ai ~ N(0,σ²); ai captures cells nested in donor.
- Mix: donor-specific latent zi ∈ {−1,+1} reverses the biological logit; aligns unknown regulatory vs transcribed allele orientations.
- Inputs: allele/total counts, donor IDs, full/null design matrices; outputs: effects, dispersion, donor variance, mixture weights and differential-ASE significance.
- Continuous/discrete contexts are fixed-effect covariates; it does not inherently lack continuous-state support.
- Inference/test: original implementation must verify optimization, integration and likelihood-ratio calibration; these are not detailed in the review.
- Strengths: donor dependence and cross-donor haplotype switching; within- and between-donor contrasts when the design identifies them.
- Weaknesses: Mix needs many donors (review suggests >20); regulatory orientation differs from within-gene SNP phasing; no advanced cross-state/gene borrowing.
- No independently estimated mapping bias, ambient component, genotype-error or dropout mechanism is described (inference).
- Reported limitations: cancer somatic variants violate constant genotype per donor; no quantitative runtime/failure benchmark in this review.

## BSCET (pp. 6–7, Table 1)
- Uses bulk ASE counts and a single-cell total-expression reference, not per-cell ASE as its direct response.
- Two stages: cell-type deconvolution followed by decomposition into cell-type-specific allelic imbalance.
- Likelihood: normal allele counts, consistent with the MuSiC deconvolution assumptions; proportions weight cell-type contributions.
- Outputs: cell-type-specific imbalance estimates/tests; priors, test statistic and runtime are not specified in the review.
- Strength: exploits abundant bulk ASE resources without needing a matched single-cell ASE assay.
- Weakness: uncertain deconvolution propagates to ASE; limited to known reference cell types; normal counts questionable at low coverage.
- Review reports those limitations qualitatively; it supplies no numerical failure benchmark.

## spASE (pp. 6–7, Table 1)
- Conditional beta-binomial logit model for spatial pixels, with fixed cell-type covariates and smooth f(d1,d2)=ΣθkBk(d1,d2).
- Inputs: allele/total pixel counts, coordinates, composition covariates; outputs: spatial ASE patterns distinct from cell-type composition.
- The smooth basis captures microenvironment-associated spatial variation; the review does not specify priors/statistic/runtime.
- Strength: can detect within-cell-type spatial effects; appropriate unit is a location rather than an isolated cell.
- Weakness (inference): coordinate/composition confounding, sparse pixel counts and spatial dependence need care; no built-in donor-phase component described.
- No direct single-cell-method failure comparison is reported; the review labels its strengths/limitations noncomparable to the core methods.

## SCALE (pp. 7–8, Table 2)
- Separate parental counts follow Poisson distributions with beta-distributed promoter-ON fractions and cell-specific scaling.
- kon describes burst frequency; synthesis/koff describes burst size; parental parameters may differ.
- Inputs: allele-resolved expression per gene/cell; outputs: bursting kinetics and tests of equal parental kinetic parameters.
- Strength: mechanistic kinetics; jointly considers both absolute allele counts instead of conditioning on their total.
- Weakness (inference): capture efficiency/kinetic identifiability and sparse counts constrain interpretation; no donor/context hierarchy in this summary.
- Specific hypothesis statistic, priors and runtime are not supplied; no direct failure benchmark in the review.

## Santoni et al. imprinting analysis (pp. 7–8, Table 2)
- Intercept-only beta-binomial, testing a mean allele fraction of 0.5 with a likelihood-ratio test.
- Calls require strong monoallelic expression (allelic proportion >0.9) as well as significance.
- Inputs: single-cell allele counts; outputs: candidate imprinted genes; no named additional package is established here.
- Strength: separates evidence of imbalance from its magnitude; overdispersion is modeled.
- Weakness (inference): monoallelic expression alone cannot establish parent-of-origin imprinting; mapping bias/XCI/cis effects need independent controls.
- Review does not provide donor hierarchy, prior, scalability, or quantitative failure benchmarks.

## scBASE (p. 8, Table 2)
- Read-counting weights ambiguous alignments by their probabilities; beta-binomial mixtures assign maternal-only, biallelic or paternal-only states.
- Partial pooling across similar cell states improves allelic-ratio estimates.
- Inputs: single-cell allele-aware reads/counts; outputs: expression-state classifications and allelic ratios for downstream analysis.
- Strength: explicitly represents monoallelic states and borrows across cells; handles cross-mapping in its read-counting stage.
- Weakness: no formal ASE or differential-ASE significance test; mapping probabilities and state assignments can be uncertain (inference).
- Priors, runtime and quantitative failure benchmarks are not specified in the review.

## PhylEx (p. 8, Table 2)
- Combines bulk DNA-seq and single-cell RNA-seq for cancer phylogeny.
- Beta-binomial mixture depends on a cell harboring a mutation and its locus being biallelically expressed.
- Jointly infers clonal tree, clone genotypes and assignments of single cells.
- Strength: connects allele counts to clonal evolution rather than assuming a single germline genotype per donor.
- Weakness (inference): tree/genotype/expression uncertainty and sparse RNA coverage can interact; it answers a different question from differential ASE.
- The review does not give detailed priors, hypothesis-test statistic, runtime or numerical failure benchmarks.

## Preprocessing and supporting software explicitly discussed (pp. 2–3, 8–9)

These packages prepare counts or support other analyses; they do not each supply a competing ASE test. Statistical test/prior and ASE benchmark failures are generally not applicable or not reported in the review.

| Package | Role and input → output | Strength / statistical caveat from review |
|---|---|---|
| STAR / Bowtie 2 | RNA reads → aligned reads | Alignment needed before calling/counting; untreated reference bias can mimic ASE. |
| GATK HaplotypeCaller | Donor-pseudobulk BAM → variant VCF | Higher combined coverage; cancer somatic variation invalidates pooling all cells indiscriminately. |
| Monopogen | Single-cell reads → SNVs | Dedicated single-cell variant calling; the review says separate imputation is needed. |
| Beagle / Michigan Imputation Server | Genotypes → imputed genotypes/haplotypes | Can support cis-eQTL analysis; phase uncertainty remains relevant. |
| WASP / STAR+WASP | Allele-swapped remapping → filtered bias-controlled alignments | Removes allele-dependent mappings; STAR integration is described as faster, without a numerical result. |
| STARsolo | Droplet reads → cell-resolved alignment/quantification | Appropriate barcode handling; 3′/5′ coverage leaves fewer informative SNPs. |
| GATK ASEReadCounter | Aligned reads + variant sites → allelic counts | Requires alignment/QC and an explicit UMI strategy; this review does not establish general UMI deduplication by the counter itself. |
| SCReadCounts | Barcode-resolved reads → per-cell SNV counts | Supports somatic-variant contexts; count production is distinct from an ASE significance test. |
| SCExecute | Barcode-stratified reads → custom per-cell analyses | Flexible execution; inferential properties depend on downstream analyses. |
| SALSA | Single-cell reads → allele-specific RNA/chromatin counts | Multimodal quantification; no distinct ASE likelihood/test is specified here. |
| scHLAcount | HLA reads + personal reference → allele-specific HLA counts | Personalized alignment; review says not extended genome-wide. |
| scphaser | Single-cell RNA variants → haplotypes | Can aggregate SNPs; reliability of RNA-only phasing is not comprehensively benchmarked. |
| ASEP | Population bulk counts → gene ASE using pseudo-phasing | Major-allele aggregation can create false imbalance near 0.5; not a primary comparator. |
| MuSiC | Bulk expression + multi-subject single-cell reference → cell proportions | Supplies BSCET deconvolution; proportion uncertainty affects subsequent ASE. |

Other software appears only as contextual citations: RASQUAL, the unified QTL frameworks, copy-number inference and MBASED. The review does not provide enough detail for a package-specific likelihood audit of those tools; they are outside the three primary comparators. Generic binomial/GLMM references may only be sanity checks.

Software audit supplement: the current [airpart manual](https://bioconductor.org/packages/release/bioc/manuals/airpart/man/airpart.pdf) specifies a Cauchy prior for ratio estimation and an LRT for differential imbalance via `allelicRatio(..., DAItest=TRUE)`. Verify which coefficients its LRT tests when donor/nuisance terms enter the formula. The [scDALI installation instructions](https://pmbio.github.io/scdali/installation) specify Python ≥3.6 and <3.10; the local Python 3.12 prototype environment does not satisfy that supported range.

## Comparison table

“Absent” means no dedicated component in the model as described; preprocessing can still address the issue. BB = beta-binomial.

| Method | Conditional BB | Context structure | Donor dependence | Latent regulatory phase | Across-gene sharing | Separate bias/ambient/dropout | Main target |
|---|---|---|---|---|---|---|---|
| scDALI | Yes | Discrete or continuous kernel | Donor fixed adjustment needed | Absent | Absent | Absent | Homogeneous/heterogeneous ASE |
| airpart | Estimation; binomial partition | Discrete fused partitions | Donor fixed adjustment possible | Absent | Gene clustering + EB | Absent | Partitions and ratios; differential ASE |
| DAESC | Yes | Discrete/continuous design columns | Donor random intercept | Mix variant | Absent | Absent | Differential ASE |
| BSCET | No; normal counts | Deconvolved cell types | Not detailed | Absent | Not detailed | Absent | Bulk-derived cell-type ASE |
| spASE | Yes | Spatial smooth + cell types | Not detailed | Absent | Not detailed | Absent | Spatial ASE |
| SCALE | No; Poisson-beta | Per-allele kinetics | Not detailed | Not detailed | Not detailed | Not detailed | Transcriptional bursting |
| Santoni et al. | Yes | Intercept | Not detailed | Absent | Not detailed | Absent | Candidate imprinting |
| scBASE | Mixture | Three allelic states | Not detailed | Not detailed | Cell partial pooling | Monoallelic states | Classification/ratios |
| PhylEx | Mixture | Cancer clones/tree | Clone structure | Clone genotypes | Joint loci/tree | Expression-state mixture | Cancer phylogeny |

## v3 family prior-art check — 2026-10-30
Searched existing supplied review, DAESC/scDALI/airpart source and notes, ASPEN, MIXALIME, SCALE, ACAT primary literature and iPSC XCI erosion work. This is targeted, not an exhaustive originality clearance. Each complete combination is provisional.
- **A: prior art found:** DAESC donor random effects/orientation and continuous covariates; scDALI kernels; airpart EB. Random slopes and spline models established.
- **B: prior art found:** Finite spike/slab and penetrance mixtures established; DAESC-Mix donor orientation. Null-only score cannot identify pi.
- **C: prior art found:** Trajectory alignment/time warping established; Cuomo differentiation heterogeneity motivates independent total-expression clocks.
- **D: prior art found:** airpart cross-gene clustering/partitions; functional mixture modules established.
- **E: prior art found:** Low-rank factor mixed models established; cis-by-context interaction established. Trans causal interpretation unproven.
- **F: prior art found:** RNA allelic imbalance and iPSC XCI erosion documented; CNV HMMs established. RNA-only segment weights not DNA-validated CNV.
- **H: prior art found:** ASPEN explicitly tests allelic mean/variance dynamics; heteroskedastic BB regression established.
- **I: prior art found:** Existing project v1/v2 endpoint capture mixture; cross-gene EB and score inference are the additions, not a new biological likelihood.
- **J: prior art found:** Wavelet/tree sparsity established; scDALI continuous effects. Calibrated local windows with donor orientation is provisional.
- **M: prior art found:** scDALI state covariance and GP/multiple-kernel learning established. Learned metric alone is not assured novelty.
- **N: prior art found:** airpart generalized fused lasso already partitions groups; ordered continuum and donor marginal score is provisional.
- **O: prior art found:** ACAT (Liu et al.2019; Liu & Xie2020) is established; omnibus use is not novel by itself.

Primary sources: https://www.nature.com/articles/s41467-023-42016-9 ; https://doi.org/10.1186/s13059-021-02593-8 ; https://doi.org/10.1093/bioinformatics/btac212 ; https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1013837 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC6407498/ ; https://arxiv.org/abs/1808.09011 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC8097692/ . No confirmed novelty claim for any ID.
