# Modeling allele-specific expression in single-cell RNA sequencing

Which genes change their allelic contribution as cells differentiate? I address this question by combining donor structure, flexible response shapes and uncertainty in allelic counts. The analysis compares **12 proposed methods and 7 variants of existing methods**, first in simulations with known truth and then in human iPSC differentiation towards endoderm.

**The central result is encouraging:** O combines response forms and achieves the highest average recall in this benchmark, **62.56%**, with **4.20% mean family FDR** across mixed scenarios. A provides a consistent foundation, recovering **58.82%** with **3.74% mean family FDR**, while I remains competitive when explicitly representing excess monoallelic observations.

```text
Public Cuomo allele counts and cell metadata
  → shared genotype and coverage screening
  → 2,707 genes, common inputs for all methods
  → donor-aware tests of changing allelic contribution
  → simulations: error control, signal recovery and precision–recall
  → human data: candidate agreement, read depth and donor replication
```

## Documents

- [Manuscript: Introduction, Methods, Results and Discussion](docs/manuscript/manuscript.md) · [PDF](docs/manuscript/manuscript.pdf).
- **Final presentation, unchanged:** [Keynote](Final_presentation.key?raw=true) · [PDF export](docs/presentation/Final_presentation.pdf) · [PowerPoint export](docs/presentation/Final_presentation.pptx?raw=true).
- [Workflow and commands](docs/WORKFLOW.md) · [Inputs and data sources](docs/INPUTS.md).
- [Results gallery](docs/RESULTS.md) · [Statistical implementation](docs/STATISTICAL_METHODS.md).
- [Presentation and table correspondence](docs/PRESENTATION_NOTES.md) · [Reproducibility scope](docs/REPRODUCIBILITY.md).

## Start with the included results

```bash
conda env create -f environment.yml
conda activate ase-analysis
python scripts/verify_release.py
python scripts/reproduce_saved_results.py
python cluster/plot_calibration_20261108.py
python cluster/plot_power_error_20261108.py --from-plotted
python cluster/plot_precision_recall_20261109.py --from-plotted
python figures/cuomo_20261105/make_figures.py
python figures/cuomo_20261105/make_exclusive_shared.py
```

These commands rebuild summaries and figures from the included tables. Model fitting is a separate step:

```bash
python scripts/restore_inputs.py
python scripts/run_gene.py --model A --index 0
```

The full processed primary and day0/day3 allele-count inputs are included in compact packs, together with frozen training artifacts and gene-level results for five primary analysis views. [WORKFLOW.md](docs/WORKFLOW.md) explains native baselines, model revisions, raw-data reconstruction and the cluster scripts.

## Results to explore

![Signal recovery and discovery error](figures/calibracion_20261108/05_power_vs_fdr.png)

The figure averages the same 48 mixed simulation scenarios for both axes. O improves recall relative to the DAESC-Mix spline comparator while substantially reducing its mean discovery error. More reads improve signal ranking; A and I remain strong alternatives. In Cuomo, O identifies 402 candidates, A 374 and I 325 within the same 2,707-gene universe.

Simulation results have known truth. Human candidate agreement describes reproducible patterns within this cohort and motivates biological follow-up; it does not directly measure real-data precision. The manuscript discusses stress conditions and replication alongside these findings.

## Repository contents

| Directory | Contents |
| --- | --- |
| `docs/` | English manuscript, presentation exports, methods, workflow and results gallery |
| `methods/` | Proposed models v1–v3, tests, native baseline adapters and compact upstream sources |
| `scripts/` | Acquisition, preprocessing, input restoration, rerunning genes and result verification |
| `data/` | Packed processed inputs, checksums, QC, expression PCs and upstream acquisition records |
| `benchmarks/` | Frozen protocols, calibration audits, training artifacts and result tables |
| `simulations/` | Generators, calibration framework and compact historical numerical results |
| `figures/` | Final figures, plotting tables and figure-generation scripts |
| `cluster/` | Original SLURM workflows and plotting/reporting code |
| `results/` | Recomputed summary tables and validation reports |

Large raw expression/count archives, installation environments, caches and redundant presentation drafts are obtained or regenerated separately. See [data attribution and upstream software](docs/THIRD_PARTY.md). Repository structure follows my tandem-repeat project.
