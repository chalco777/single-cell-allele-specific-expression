# Calibration results for a progress presentation
Generated on Skyriver with Python and Seaborn using saved results only. No new simulations or model fits.

## What to present
Use figure 1 as the main slide, figure 2 as the diagnostic slide, and figure 3 as backup. All figures retain all 19 methods.
1. Calibration and availability: “When there is no true dynamic mean effect, a nominal 5% test should reject about 5% of cases. I compare that observed rate with uncertainty, and separately report invalid outputs.”
2. Mechanisms and depth: “A method can behave well in the simple null and fail when capture or dispersion changes. White means 5%; red means more false positives; blue means fewer.” These cells use valid p-values only.
3. FDR: “After BH correction, I estimate the mean proportion of discoveries that are false in each simulated family. Full scenarios matter because the alternative signals change the number of discoveries.” This figure is intentionally detailed; use the vector PDF for zooming.

## Why several datasets share a distribution
All these project simulators use a common beta-binomial observation backbone, with Poisson total coverage, donor intercepts and changing signal/technical components. For most generators, their distinct trajectory or donor response is multiplied by the effect parameter. At effect = 0, that distinction disappears.
Thus 13 labels have the same basic null law: DAESC_BB, DAESC_Mix, scDALI, airpart, A, B, C, D, E, J, M, N, O. Different random seeds produce different realizations of the same law; these are not duplicate count matrices.
The five null laws are:
- Basic beta-binomial: the 13 labels above.
- Static donor abnormality: F.
- Dynamic precision/dispersion: H and variance_only.
- Capture-dependent endpoint contamination: I.
- State-linked capture and endpoint contamination: capture_confounded.
At depths 3, 10 and 30, these yield 15 distinct null mechanism/depth combinations, not 54 distinct null laws.
Sixteen generators have alternatives, with effects 0.25, 0.5 and 0.8; variance_only and capture_confounded are entirely null. Keep all 18 x 3 = 54 full scenarios for FDR.
The simulators are project implementations inspired by model mechanisms, not exact reproductions of published simulators. Do not describe the benchmark as each model being tested on data sampled exactly from its full fitted likelihood.

## Verified numerical findings
Latest H: H-dynamic-dispersion-cluster-score-v1, revision hash 864e5fa947a721a34b3431f4ddd13288ba107fad1e6d1ddb39d1e117ef9fb377.
The figures use H fresh-count confirmation seed 20261104, not legacy H and not its shared-count seed 20261102 results.
- H basic type-I rate: 4.59%, block 95% CI 4.44–4.74%.
- H stress type-I rate: 4.42%, block 95% CI 4.16–4.67%.
- H has no missing or invalid null outputs in these 54 comparable scenarios.
- H mean family FDR across those scenarios: 0.97%; largest scenario estimate: 2.075%.
- O basic type-I rate: 5.02%, CI 4.88–5.17%; stress: 7.27%, CI 6.99–7.56%.
- O mean FDR across full scenarios: 4.83%, but its largest scenario estimate is 30.5%. Thus its overall average hides mechanism-specific failure.
- Largest invalid-null fraction among the plotted method/condition combinations: DAESC-Mix spline, 6.7%, under static donor abnormality at depth 3.
These results support scoped conclusions about calibration, not a claim that H is the best method. Low FDR can accompany low power; these figures do not establish a power advantage.

## Design and uncertainty
Main comparable design: 20 donors x 25 cells = 500 cells per synthetic feature, continuous state from 0 to 1. These are artificial allele-count data, not the real Cuomo observations.
Each full scenario contains 200 families of 13 synthetic features: usually 10 null plus 3 alternatives. The two all-null stress generators have 13 nulls. Each scenario therefore contains 2600 features; the usual mixed scenarios contain 2000 null features.
Training panels contain 60 separate synthetic features per coverage/family. Metadata and training are shared across scenario labels with the same family index. The audit therefore uses 200 joint family-index bootstrap blocks, not 9600 independent scenario-families.
Figure 1 uses recorded rejections / all attempted null outputs; invalid outputs do not count as rejection and are displayed separately. Figure 2 uses recorded rejections / valid null p-values. Figure 3 uses within-family BH q = 0.05, invalid p-values treated as no rejection.
H uses fresh counts but reuses existing training artifacts and metadata. It is not a completely independent training study. Other methods use seed 20261102; H uses 20261104. These are descriptive comparisons, not paired H-versus-other-method tests.
H's wider registered plan had 132 strata. These figures explicitly use the 54 continuous-state, 20-donor strata comparable to the other methods; they do not claim completion or validation of the entire 132-stratum plan.
The original all-or-nothing 54/54 eligibility veto was withdrawn. Present rates, uncertainty, failures and applicable mechanisms rather than universal pass/fail labels.
Family FDR here is for 13-feature testing families; it is not evidence of genome-wide FDR control.

## Input paths on Skyriver
Project root: /home/adrianc/sc2_project_20261030_full/
- simulations/results/v3_calibration/confirmation/inputs/coverage_{3,10,30}/{generator}/chunk_XXXX/family_N/: frozen inputs for the original comparisons. counts.npz contains A (allelic counts) and D (total counts); A.tsv.gz and D.tsv.gz are text equivalents; cells.tsv contains donor/state/capture metadata; genes.tsv contains synthetic feature identifiers; truth.tsv records effects and family IDs; manifest.json records seed, provenance and checksums.
  Verified example: simulations/results/v3_calibration/confirmation/inputs/coverage_3/DAESC_BB/chunk_0000/family_0/
- simulations/results/v3_calibration/confirmation/training/cov3_family0/artifact.json: verified example of the independently generated training-panel-derived artifact, not the target outcomes.
- simulations/results/v3_H_score/confirmation/stratum_000/ through stratum_053/: latest H's comparable raw saved output chunks and rows, seed 20261104. H generates its fresh input counts deterministically in cluster/v3_h_score.py; do not mistake the original frozen seed-20261102 matrices for H's fresh counts.
- benchmarks/results/v3_publication/H_score/simulation/rows/stratum_000.parquet through stratum_053.parquet: consolidated latest H rows, including truth, p-values, validity and revision hash.
- benchmarks/results/v3_publication/simulation/rows/coverage_{depth}_{generator}.parquet: consolidated shared-count outputs for the original method comparison.
- benchmarks/results/cuomo_null_audit_20261105/: audited aggregation tables read by this plotting script. null_macro_H_fresh.csv and null_mechanisms_H_fresh.csv supply H's type-I results; H_fresh_fdr_by_full_scenario.csv supplies H's FDR. Shared tables supply the other methods.

## Outputs and reproducibility
Remote output directory: /home/adrianc/sc2_project_20261030_full/figures/calibracion_20261108/
Local copy: /Users/adrianchalco/Documents/sc2_project/figures/calibracion_20261108/
Script, on both hosts relative to project root: cluster/plot_calibration_20261108.py
PNG and vector PDF versions of all three figures are included.
plotted_macro.csv, plotted_null_mechanisms.csv and plotted_fdr.csv are the exact combined data used in the figures, with latest H replacing shared-count H.
Other copied source tables preserve their original contents and names: shared tables still contain shared H for provenance; they are not the exact combined plotting tables.
manifest.json contains source-table SHA256 hashes and package/version provenance.

Suggested closing statement: “I have completed a calibration comparison across five actual null mechanisms and three depths. The methods behave differently under technical stress. The current H revision is slightly conservative in the tested conditions, while some other methods show mechanism-specific inflation. I corrected the interpretation of repeated null distributions and retained uncertainty and numerical failures in the comparison.”
