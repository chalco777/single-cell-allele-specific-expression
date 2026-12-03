# Inputs and data sources

## Included processed inputs

| Pack | Contents | Restored destination |
| --- | --- | --- |
| `data/inputs/cuomo_pseudotime/` | Full 2,707-gene primary counts, metadata, genes and original manifest | `benchmarks/results/cuomo_pseudotime/input/` |
| `data/inputs/cuomo_day0_day3/` | Full 2,707-gene secondary counts, metadata, genes, filtering audit and original manifest | `data/processed/cuomo/benchmark_day0_day3/` |
| `benchmarks/results/cuomo_pseudotime/artifacts/` | Frozen fold artifacts and training records | Used directly by the proposed methods |
| `data/processed/cuomo/expression_pca.npz` | Total-expression PCs used in donor clocks/factors | Used directly |
| `figures/cuomo_20261105/source_tables/` | Gene-level results for full, training, heldout, half and quarter depth | Used directly for result reproduction |
| `benchmarks/results/cuomo_null_audit_20261105/` | Null/family counts, calibration summaries and uncertainty audits | Used directly |
| `figures/calibracion_20261108/` | Exact plotting tables, PR curves, AP and figures | Used directly |

The input packs split an original compressed NPZ only when needed to keep individual files below 40 MB. This is binary splitting, not filtering or loss of observations. `scripts/restore_inputs.py` recreates the original bytes and verifies their hashes. Cell metadata are gzip-compressed without changing the decompressed file.

Arrays `A` and `D` are gene × cell, integer counts with 0 ≤ A ≤ D. Rows match `genes.tsv`; columns match `cells.tsv`. Zero D carries no conditional allelic information. Cell metadata include biological donor, original line identifier, differentiation day, pseudotime/state, capture covariates and training/held-out labels. These identifiers derive from the publicly deposited open-access subset.

## Public source data

The input derives from [Cuomo's Zenodo record 3625024](https://zenodo.org/records/3625024), associated with [Cuomo et al. 2020](https://doi.org/10.1038/s41467-020-14457-z). The record distributes the open-access line ASE tables under CC BY 4.0 and describes GRCh37 `chrom_position_ref_alt` variants. Only heterozygous variants with counts are supplied for each donor.

| Original file | Bytes | Published MD5 |
| --- | --- | --- |
| `ase_aggregated_by_donor_open_access_lines.tar.gz` | 844713352 | bb2e523b113a884186d53ed6562df27a |
| `cell_metadata_cols.tsv` | 40856728 | c2e1fd0b1b268047bdcbdbb2f6dab0cb |
| `raw_counts.csv.zip` | 2543502178 | 86044a350cc08ec7c0ad4068206bda0e |

Original acquisition records, including SHA256, are in `data/raw/provenance/`. Raw archives are downloaded rather than duplicated in Git. No controlled-access DNA VCF or reconstructed regulatory phasing is included.

## Reference resources

- GENCODE: `gencode.v44lift37.annotation.gtf.gz`, from the official GRCh37 release.
- UCSC/ENCODE: `wgEncodeCrgMapabilityAlign75mer.bigWig`, hg19 CRG 75-mer alignability.
- `scripts/download_references.py` records source URLs and verifies the historical SHA256 checksums.

The full raw-to-processed pipeline is in [WORKFLOW.md](WORKFLOW.md). Extra full SNP matrices and intermediate expression HDF5 are regenerated from those sources. The released primary counts and frozen artifacts allow fitting without those larger intermediates.

## Data scope

The study uses one real biological cohort. Read thinning and donor splitting provide sensitivity/replication views within it. Simulation truth comes from the project generators and is kept separate from human candidate lists. [STATISTICAL_METHODS.md](STATISTICAL_METHODS.md) links each result to its denominator and implementation.
