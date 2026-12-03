from pathlib import Path
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]
p=ROOT/'data/processed/cuomo'
g=pd.read_csv(p/'genes.tsv',sep='\t');m=pd.read_csv(p/'cells.tsv',sep='\t')
i=int(g.index[g.gene_name=='NMU'][0])
a=sparse.load_npz(p/'gene_alt.npz').getrow(i).toarray().ravel()
n=sparse.load_npz(p/'gene_total.npz').getrow(i).toarray().ravel()
pd.DataFrame(dict(cell=m.cell_name,subj=m.donor_long_id,biological_donor=m.donor,x=m.pseudo,y=a,n=n)).to_csv(ROOT/'benchmarks/NMU_reproduction_input.tsv',sep='\t',index=False)
print(g.loc[i].to_dict())
