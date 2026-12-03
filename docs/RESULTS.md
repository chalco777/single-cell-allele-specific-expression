# Results gallery

The results follow the presentation's sequence: error control, signal recovery and human candidates. Exact source tables accompany every figure.

## Error control

![Type-I calibration](../figures/calibracion_20261108/01_resumen_calibracion.png)

[Mechanism and depth detail](../figures/calibracion_20261108/02_mecanismos_y_profundidad.pdf) · [Full scenario FDR](../figures/calibracion_20261108/03_fdr_escenarios.pdf)

O combines strong recovery with favorable mean discovery error; H shows the value of separating variability from mean response. Mechanism-specific rates identify where each approach can be improved.

## Signal recovery

![Recall and FDR](../figures/calibracion_20261108/05_power_vs_fdr.png)

[Power by effect and depth](../figures/calibracion_20261108/04_power_by_effect_and_depth.pdf)

Across the same mixed scenarios, O recovers 62.56% of true signals at 4.20% mean family FDR. A and I remain competitive, with recall of 58.82% and 58.44%.

![Precision–recall](../figures/calibracion_20261108/06_precision_recall_by_depth.png)

Increasing coverage improves signal ranking. O leads average precision at depths 3 and 10; I leads at depth 30. [Exact AP](../figures/calibracion_20261108/06_average_precision.csv).

## Human candidates

![Candidates and overlap](../figures/cuomo_20261105/01_candidate_yield_and_overlap.png)

O identifies 402 candidates, A 374 and I 325. Most candidates of O and A are shared with at least one other method. [Candidate table](../figures/cuomo_20261105/plotted_candidate_counts.csv) · [Jaccard table](../figures/cuomo_20261105/plotted_jaccard.csv).

![Shared and exclusive candidates](../figures/cuomo_20261105/01C_exclusive_shared_candidates.png)

All nineteen methods contribute to shared/exclusive classification even though this panel displays seventeen bars. [Values](../figures/cuomo_20261105/plotted_exclusive_shared.csv).

## Depth and donor follow-up

![Read-depth sensitivity](../figures/cuomo_20261105/02_read_depth_robustness.png)

![Donor replication](../figures/cuomo_20261105/03_donor_replication.png)

For A, six of seven evaluable training candidates are significant again in held-out donors. The panel also keeps the full training-candidate denominator visible. [Methods and interpretation](manuscript/manuscript.md).
