# Publication reporting amendment — 2026-11-04

Authorized scope: extend the already queued summary job 1533282. Read saved outcomes and frozen inputs only. Do not fit models, generate simulation data, resample observations for model inference, change thresholds, rewrite gate.json, or render figures. Post-hoc descriptive analyses are independent of gate decisions. Bootstrap resampling of saved family-level performance measures is reporting uncertainty, not a new model fit.

## Figure-data coverage

1. All 19 methods, 18 generators, three coverages, effect sizes, 200 independent families: complete row-level outcomes including failures, diagnostics and provenance; calibration matrices; type-I at multiple alpha; family FDR/FWER; QQ points and bands; p-value histograms/ECDF; scenario rankings and own-generator exclusions.
2. Nominal/BH and empirical size-adjusted power; fixed-threshold operating curves; ROC/PR, AUC/pAUC/AP; paired differences against every existing variant and the resampled best variant; confidence intervals; pooled, coverage, generator and leave-own-generator-out summaries. Same-family matching is mandatory. Invalid results remain in unconditional denominators and are also reported separately. Size adjustment uses disjoint calibration/evaluation families, alongside an explicitly in-sample descriptive version; all thresholds and achieved sizes are exported.
3. Every real gene × method × benchmark × view: raw p, BH/BY q, candidate membership, diagnostics, timing, availability, saved coefficients where recoverable. Export all pairwise concordances, overlap signatures, candidate-count curves, rank/p-value scatter inputs, failure classifications and method/hypothesis metadata. Retain coarser airpart hypothesis and incompatible effect units explicitly.
4. Donor-heldout replication with eligibility and all denominators, both selected-set BH and full-universe BH; allele-wise read thinning at 1/2 and 1/4; matched pair rows, candidate retention, rank concordance and within-method effect concordance. F's transductive limitation is explicit. Compare primary/secondary without treating their different hypotheses as truth-equivalent.
5. Frozen-input metadata, gene/cell coverage, donor × day × split counts, saved PCA/UMAP, donor × pseudotime-bin allele sums for all genes; donor-level intervals and allele histograms. These are descriptive sums, not new fitted trajectories; no unphased ALT is labeled parental allele. These support cohort/QC, trajectory examples, depth confounding and donor heterogeneity plots.
6. Per-row/aggregate timing, saved RSS where present, null/pilot/resampling/analytic stages, sequential sample counts and precision floors, native optimizer warnings, saved native parameters, training/artifact metadata, scheduler/accounting inventory. No invented CPU-hours, scalability or bias/coverage comparisons when estimands or SEs were not saved.
7. Historical v1/v2 and initial v3 paths inventoried separately, never pooled with current v3. Unavailable metrics (alternative-fit effects/SE, model ablations, parent-of-origin, external truth, cross-study replication, memory not recorded) are listed with reasons.

## Outputs

`benchmarks/results/v3_publication/`: CSV + Parquet for every table (large tables partitioned), methods/scenarios/catalog, data_dictionary.md for every column with units and provenance, FIGURE_INDEX.md mapping panels to tables, REPORT_publication.md, coverage checks, input hashes/job IDs/versions and completion manifest. No images. Raw normalized outcomes plus diagnostic JSON retain information beyond current summary choices.

The active summary is1535411 from the H workflow;1533282 was cancelled by that workflow. Its sealed H runner remains unchanged. The existing pending summary uses an isolated WorkDir containing a report-only entry wrapper for the exact relative command in its submitted script. This bypasses gate-dependent interpretation, fit repairs and legacy figure generation without altering H's scientific hash or resubmitting a job. See logs/v3/publication_entry_1535411/audit.json and PUBLICATION_FIGURE_COVERAGE.md. The earlier original-summary CLI change and CPU wrapper checksum are preserved; do not rerun v3_install_report.py.

Runtime target:4 CPUs /16 GiB on existing1535411, with all existing afterany dependencies preserved. Confirm applied values in the scheduler/audit rather than infer them from this plan. Dependencies live only in `.envs/v3-report-libs` (PyArrow). During preparation only fixed-fixture tests and launch/environment checks are run; full report execution waits for the scheduled job's dependencies. No hold is added or removed.

## H score revision update

Current H is H_score_v1 (frozen). For comparison it is evaluated on the identical saved seed20261102 counts of the 54 comparable scenarios and enters every paired table exactly like the other 18 variants. Its independent validation is the fresh seed20261104 run of the same 54 scenarios (strata 0-53) with separate type-I/FDR/ROC/power, failure/MC summaries; the H gate counts invalid nulls as rejections in family-FDR sensitivity; reproduce this alongside the descriptive p1 policy. Never pair gene_id strings across the two namespaces. Legacy H and the non-comparable strata 54-131 were deleted (2026-11-04). Real-data matrices use the new revision on all10 cases, with saved nuisance-dispersion profiles.

## Methods and source rationale

- Morris, White & Crowther (2019), ADEMP: show scenario factors, estimands, side-by-side performance and Monte Carlo uncertainty. https://doi.org/10.1002/sim.8086
- Williams et al. (2024), transparent simulation reporting: report design and code/analysis provenance. https://doi.org/10.1111/2041-210X.14415
- Pawel et al. (online 2025; issue 2026), method missingness: retain and quantify non-convergence/failures rather than silently delete repetitions. https://doi.org/10.1080/00031305.2025.2540002
- scDALI (2022): context heterogeneity, calibration, power and raw cell-state patterns. https://doi.org/10.1186/s13059-021-02593-8
- airpart (2022): interpretable allele-ratio patterns and uncertainty; coarser group contrasts remain labeled. https://doi.org/10.1093/bioinformatics/btac212
- DAESC (2023): continuous/binary type-I/power, multi-donor effects and pseudotime. https://doi.org/10.1038/s41467-023-42016-9
- ASPEN (2025): distinguish mean and variance targets and document expression/depth/cell-count dependence. https://doi.org/10.1371/journal.pcbi.1013837
- DAESC+ (2026): parameter agreement, significance-set overlap across thresholds and runtime/hardware context. https://doi.org/10.1186/s12859-026-06426-y
- spASE (2024) informs raw allele-proportion/coverage/uncertainty presentation only; this project has no spatial data and will not fabricate spatial panels. https://pmc.ncbi.nlm.nih.gov/articles/PMC11229351/

These sources motivate the reporting design; they do not endorse this implementation, validate the new models or authorize adding new comparator fits.
