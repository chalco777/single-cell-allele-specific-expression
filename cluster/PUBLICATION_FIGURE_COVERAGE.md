# Publication figure-data coverage, updated 2026-11-04

This is a reporting specification, not a plan for new fits. Job1535411 will read saved outputs/frozen inputs and export CSV+Parquet, a schema/data dictionary, exact source hashes and a table-to-figure index. It will not render figures. Gate decisions, missing gate files and failed calibration never select which outcomes are collected. All candidates remain descriptive unless independently validated.

## Versions and comparison units

- Original confirmation:19 variants, seed20261102,54 scenarios (18 generators ×3 depths),200 independent13-feature families/scenario. The old H is preserved as superseded, never labeled as the new H.
- Active H: H_score_v1 (frozen, unchanged revision). Comparison run: the identical saved seed20261102 counts of the 54 comparable scenarios used by every other model (`simulations/results/v3_H_score/shared_counts`, inputs sha256-verified and rebuilt bit-for-bit); it occupies the H slot in all main simulation/calibration/power tables. Independent validation: fresh seed20261104 draws of the same 54 scenarios (registered strata 0-53, `H_score/*` tables), never gene-paired with seed20261102. Binary/donor-stress strata 54-131 were cancelled and deleted as non-comparable (user decision 2026-11-04).
- Active real comparison:12 new models (H represented by H_score_v1) and7 native variants,2707 frozen genes, two benchmarks ×five views. Superseded legacy H outputs were deleted; only the observed-null fit times H_score_v1 reused are archived (`logs/v3/H_legacy_null_archive`).
- Simulation paired forests use genuinely shared families/counts for all 19 methods, H_score_v1 included (stratified paired family bootstrap). No registered superiority claim; the fresh-count H tables are a separate validation, not a comparison.

## Main figure families and required panels

| Figure family | Suggested panels | Exported source tables | Required interpretation |
|---|---|---|---|
| Cohort and task | frozen-gene/filter flow, donor×day heatmap, saved UMAP, pseudotime/capture/depth distributions | `cohort/summary`, `gene_annotation`, `gene_coverage`, `cells/*`, `donor_day/*`, `eligibility_*`, `metadata/methods`, `metadata/scenarios` | biological donors are units; ALT read-SNP counts are unphased and are not unique molecules |
| Calibration | method×scenario matrices of type-I/FDR and their upper bounds, alpha curves, pass counts with denominators | `calibration/scenario_metrics`, `rankings`, `H_score/calibration/scenario_metrics`, `rankings`, `gate_reproduction` | show all scenarios, both invalid policies; show shared-count H beside its fresh-count validation of the same 54 scenarios; no color/selection depending on global gate |
| Operating power | effect-size curves at each depth, nominal versus size-adjusted power, achieved null size, best-baseline and vs-A forests | `power/scenario_metrics`, `aggregate_metrics`, `family_power`, `paired_differences`, `thresholds/*`; `H_score/power/*` | crossfit thresholds use disjoint families; H_score_v1 paired on identical counts like every other model |
| Real outcomes and concordance | candidate counts over BH/BY thresholds, p/rank scatter, agreement heatmaps, UpSet intersections, annotated genome-wide selected-SNP signal | `real/rows/*`, `wide/*`, `method_summary`, `candidate_count_curves`, `concordance`, `candidate_signatures/*`, `intersection_counts`; annotation positions | number of candidates/overlap is not truth-based accuracy; airpart tests a coarser group contrast; absent secondary variants stay absent |
| Robustness | donor-heldout flow and conditional/unconditional replication, training/heldout scatter, thinning retention and p/effect concordance, primary/secondary agreement | `reliability/summary`, `replication_rows/*`, `downsampling_rows/*`, `primary_secondary` | frozen eligibility; few heldout genes; F is transductive; different benchmark hypotheses are sensitivity, not identical replication |
| Cost and reliability | elapsed-time distributions/tradeoffs, valid/missing/error rates, null/analytic/pilot/resampling phases, saved memory availability | `cost/method_summary`, `simulation_summary`, `saved_training_artifacts`, `reliability/failures`, `simulation_failures`, raw outcome diagnostics; H cost/failure tables | elapsed fit durations are not allocation CPU-hours or a scaling experiment; native warning p-values remain numeric and flagged |

## Supplementary figure families

1. Null QQ plots (1001 points/scenario/method),20-bin p histograms, and calibration tails at alpha .001/.005/.01/.025/.05/.1/.2. Uniform-order bands are an explicitly iid reference; family dependence is not hidden.
2. Family FDP/FWER distributions at all seven q levels, both H failure policies, and numerical-failure rate by truth/effect.
3. Exact tie-aware ROC and PR point tables, low-FPR zoom, AUC, unstandardized pAUC(FPR≤.1), average precision, and delete-family jackknife intervals. Both valid-only and invalid-as-p1 views are retained.
4. Generator-specific, existing-generator/stress-only, new-generator-only and leave-own-generator-out summaries; all coverage and effect strata. Pooled family means have balanced scenario counts for every method, H included.
5. H-specific design×donor×depth calibration/power panels, invalid worst-case FDR, numeric gate reproduction, timeouts, nuisance gradient/integration errors, nuisance-boundary/eigenvalue diagnostics, fixed-B counts and p-value floors.
   H real elapsed time is incremental when an old observed null was reused. Row tables and method cost summaries retain a separate inclusive estimate adding the stored old null-fit time where available; missing reuse cost remains missing. Simulation H fits do not use these real-null hints.
6. H fixed-B tail intervals and BH-boundary sensitivity. These are conditional Monte Carlo intervals, not scientific-effect uncertainty; pointwise intervals do not jointly certify a gene set.
7. H dynamic null precision profiles reconstructed from stored log-kappa/loading and frozen chromosome-excluded dispersion templates. Pseudotime uses101 positions; binary shows only0/1. These are fitted nuisance profiles, not new alternative mean trajectories or confidence ribbons.
8. Native DAESC coefficient/dispersion/donor-variance/orientation distributions and likelihood-ratio p consistency. The read-only native audit reconstructs the documented chi-square survival calculation but never repairs p-values or certifies calibration.
9. All-gene donor×state allele-count sums, raw allele-fraction histograms by depth and state, read-weighted/equal-donor summaries and donor-cluster intervals. Supports arbitrary exemplar plots without outcome-based restriction to selected genes.
10. Coverage/capture/mappability/donor-count versus invalidity, candidate status, cost or saved nuisance estimates; raw coordinates for Manhattan-style summaries are selected SNP positions, not invented causal variant locations.
11. Exact real candidate sets across q values, exclusive/shared candidates, full p/effect/q matrices, chromosome/fold annotations and diagnostic JSON for later rank, scatter, heatmap or enrichment-set preparation. No enrichment or external-data analysis is run here.
12. Historical v1/v2 summaries, existing BB ablation and superseded H saved rows, clearly segregated from current validation. No new ablations or favorable outcome subset selection.

## Limits that must remain visible

Unstored alternative effects/SEs, donor score vectors, model-specific trajectory uncertainty, strict F replication, cross-study truth, parent-of-origin, complete memory/scaling data, and missing secondary baseline variants cannot be invented. `metadata/unavailable_metrics` lists these explicitly. Null score projections and native logit slopes are not a shared effect estimand. Gene-dependent uncertainty approximations are labeled as descriptive.

## Scientific sources checked online for this reporting design

- Morris et al.,2019, [ADEMP simulation reporting](https://doi.org/10.1002/sim.8086): design/estimand clarity, common simulated datasets, performance uncertainty and graphical reporting.
- Williams et al.,2024, [transparent simulation reporting](https://doi.org/10.1111/2041-210X.14415): explicit reporting and provenance.
- Pawel et al.,2025 online/2026 issue, [failures and non-convergence](https://doi.org/10.1080/00031305.2025.2540002): report missingness and its handling rather than silently deleting failed methods/repetitions.
- Heinen et al.,2022, [scDALI](https://doi.org/10.1186/s13059-021-02593-8), Mu et al.,2022, [airpart](https://doi.org/10.1093/bioinformatics/btac212), and Qi et al.,2023, [DAESC](https://doi.org/10.1038/s41467-023-42016-9): context-specific allelic effects, calibration/power and interpretable allele patterns.
- Petrova et al.,2025, [ASPEN](https://doi.org/10.1371/journal.pcbi.1013837): mean versus dispersion targets and depth/cell-number dependence motivate separating biological mean signal from nuisance/variance stress.
- Cui & Qi,2026, [DAESC+](https://doi.org/10.1186/s12859-026-06426-y), especially Fig4: native parameter agreement, overlap across significance thresholds and hardware-aware runtime reporting.
- Kline & Santos,2012, [score wild bootstrap](https://eml.berkeley.edu/~pkline/papers/ScoreFinal_web.pdf) and Zhu & Zhang,2006, [mixed-model homogeneity scores](https://doi.org/10.1214/009053606000000380): the H revision's declared inferential context; publication of methodology does not validate this implementation.

These are figure-data design choices inferred from the sources and the saved project design. They do not add methods/datasets, endorse the new models or replace empirical calibration.
