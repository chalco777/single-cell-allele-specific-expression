"""Finish coverage-only gene/SNP selection using official annotation/mappability."""
from pathlib import Path
import pandas as pd
from scipy import sparse
from process_cuomo import finish_genes,OUT

if __name__=='__main__':
    finish_genes(sparse.load_npz(OUT/'snp_total.npz'),sparse.load_npz(OUT/'snp_alt.npz'),
                 pd.read_csv(OUT/'cells.tsv',sep='\t'),pd.read_csv(OUT/'snp_coverage.tsv.gz',sep='\t'))
