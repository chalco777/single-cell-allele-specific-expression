# Precision–recall figure
Read left to right: nominal coverage 3, 10, 30. Each line is a method.
Existing methods (DAESC, scDALI, airpart) use dashed lines; all 12 new models use solid lines.
X: TP/(TP+FN). Y: TP/(TP+FP). Upper-right is desirable.
Curves vary a p-value selection threshold, not the BH q=0.05 decision used in figures 4–5.
At each depth, all 16 signal-containing generators contribute 600 signals and 2000 nulls each; the two entirely null generators are excluded.
The 3 effects are equally represented. The positive fraction is 3/13 = 23.08%; PR performance depends on this fraction.
Saved generator-specific cumulative TP/FP counts are pooled at every distinct saved threshold. Curves are sampled at both sides of a 1001-point recall grid for plotting; average precision uses the complete exact threshold union, not plotted subsampling.
Ties are included together. Invalid p-values receive p=1 and remain in the denominator; all features enter at the final threshold.
The initial precision=1 at recall=0 is the no-discovery plotting convention, not observed perfect performance.
All 19 methods, including H (H_score_v1 = H-dynamic-dispersion-cluster-score-v1), use the identical saved seed-20261102 counts. Paired curves; no confidence bands.
Inputs: benchmarks/results/v3_publication/power/roc_pr/coverage_{depth}_{generator}.parquet.
No new simulations or fits. Exact source hashes are recorded in 06_precision_recall_manifest.json.
