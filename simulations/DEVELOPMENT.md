# Development simulation scope

`run_development.py` is an exploratory numerical experiment: 20 simulated donors × 25 cells per feature; total coverage means 3, 10 or 30; context effects 0/.8; independent technical anchors known to the generator; 8 replicates per combination. An additional gamma-Poisson allele generator checks one form of model misspecification at coverage setting 10. This generator has independently produced totals; coverage is only a generator setting, not guaranteed observed mean. Base seed 20261029, with deterministic configuration-specific offsets. There are 64 features overall, not 64 real genes.

The null-refitted bootstrap uses B=39 (minimum p=.025). It is far too small for a gene-wide FDR study and the null count is far too small to certify calibration at .05. Primary scDALI/airpart/DAESC benchmarks and real-data reproduction are blocked and **are not part of this run**. No power superiority, true FDR control or scalability conclusion is available. Fits use Q=25 GH nodes; a separate Q sensitivity check is required before interpreting estimated effects.

Run from the root:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 .envs/ase-novel/bin/python -m simulations.run_development --replicates 8 --draws 39 --workers 10
```

The output directory must be new; use `--out simulations/results/another_development_run` to preserve prior results. Run metadata hash the source and frozen protocol; raw JSONL retains every null/full fit, fit failure and bootstrap statistic. Worker peak RSS measures process high-water usage, which can include previous jobs in that worker; it is not per-feature incremental memory and must not be compared to an independently measured baseline's allocation estimate.

Confirmatory experiment requirements are in `../benchmarks/PROTOCOL.md`. The intentionally small development study does not satisfy them. Outcome-based code fixes require new versioned/amended validation, never retroactive replacement of old results.
