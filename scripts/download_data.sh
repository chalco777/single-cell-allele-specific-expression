#!/usr/bin/env bash
# Usage: bash scripts/download_data.sh [core|extras]
# Files are written to data/raw/<dataset>/ (resumable; re-run to continue).
set -euo pipefail
cd "$(dirname "$0")/.."
RAW=data/raw
dl() { mkdir -p "$(dirname "$2")"; curl -L --fail -C - --retry 5 -o "$2" "$1"; }

# --- CORE: Cuomo endoderm differentiation (iPSC, ~0.9 GB) ---
# ASE aggregated by donor + cell metadata. Used by scDALI and DAESC papers.
Z=https://zenodo.org/api/records/3625024/files
dl "$Z/ase_aggregated_by_donor_open_access_lines.tar.gz/content" "$RAW/cuomo_endoderm/ase_aggregated_by_donor_open_access_lines.tar.gz"
dl "$Z/cell_metadata_cols.tsv/content"                           "$RAW/cuomo_endoderm/cell_metadata_cols.tsv"
tar -xzf "$RAW/cuomo_endoderm/ase_aggregated_by_donor_open_access_lines.tar.gz" -C "$RAW/cuomo_endoderm/"

[ "${1:-core}" = "extras" ] || { echo "core done"; exit 0; }

# --- EXTRAS ---
# Cuomo expression matrices (2.5 GB each; only if needed)
dl "$Z/raw_counts.csv.zip/content"            "$RAW/cuomo_endoderm/raw_counts.csv.zip"

# Deng 2014 mouse F1 embryos (airpart dataset, 0.1 GB; per-cell expression files)
G=https://ftp.ncbi.nlm.nih.gov/geo/series
dl "$G/GSE45nnn/GSE45719/suppl/GSE45719_RAW.tar" "$RAW/deng2014/GSE45719_RAW.tar"

# GSE164978 mouse CD8 T cells (0.1 GB expression counts only, no allele split)
dl "$G/GSE164nnn/GSE164978/suppl/GSE164978_cd8t_scRNA_counts.txt.gz" "$RAW/gse164978/cd8t_scRNA_counts.txt.gz"
echo "extras done"
