# Power and error figures

Mode: shared_counts_paired

All 19 methods on identical simulated counts (seed 20261102); H = latest H_score_v1. Paired comparison.

Power is TP/(TP+FN), after BH within each 13-feature family at q=0.05. A failed fit is a missed signal.

Power and FDR in the scatter average the same 48 mixed scenarios: 16 generators at 3 depths, 200 families each. The two all-null stress scenarios have no recall and are excluded from both axes of this plot. Do not compare its mean FDR directly to the earlier mean over all 54 scenarios.

Upper-left is desirable only while maintaining useful error control. The 5% reference is a nominal target, not proof of calibration. A point left of it is not automatically best, and averages can hide failures. Figure 3 must remain alongside it.

H is the latest revision only (H_score_v1, H-dynamic-dispersion-cluster-score-v1), run on the same seed-20261102 counts as the other 18 methods (job 1535624). The legacy H is excluded. The separate fresh-count H run (seed 20261104) is an independent validation and is not plotted here.

Current figures: 04_power_by_effect_and_depth.png/.pdf and 05_power_vs_fdr.png/.pdf. Files with shared_counts in their names are older averaged-effect versions and are superseded by these figures.

Input files are SHA256-recorded in power_manifest.json. Exact plot values are in 04_power_plotted.csv and 05_power_error_plotted.csv.
