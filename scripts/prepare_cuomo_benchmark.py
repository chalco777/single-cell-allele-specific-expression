"""Create and freeze common primary matrices after shared published genotype QC."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
from scipy import sparse
ROOT=Path(__file__).resolve().parents[1]

def main():
    p=ROOT/'data/processed/cuomo';out=p/'benchmark_day0_day3';out.mkdir(exist_ok=True)
    genes=pd.read_csv(p/'genes.tsv',sep='\t');meta=pd.read_csv(p/'cells.tsv',sep='\t')
    A=sparse.load_npz(p/'gene_alt.npz');N=sparse.load_npz(p/'gene_total.npz')
    donor_levels=np.sort(meta.donor.unique());ids=pd.Categorical(meta.donor,categories=donor_levels).codes
    donor_map=sparse.csr_matrix((np.ones(len(ids),dtype=int),(np.arange(len(ids)),ids)),shape=(len(ids),len(donor_levels)))
    total=(N@donor_map).toarray();alt=(A@donor_map).toarray()
    ratio=np.divide(alt,total,out=np.full(alt.shape,np.nan),where=total>0)
    bad=(ratio<.02)|(ratio>.98)
    use=meta.day.isin(['day0','day3']).to_numpy();cells=meta.loc[use].copy().reset_index(drop=True)
    cols=np.flatnonzero(use);day=(cells.day=='day3').to_numpy();ds=ids[use]
    capture=-meta.log10_total_counts_ERCC.to_numpy(dtype=float)
    capture=(capture-np.nanmean(capture))/np.nanstd(capture);capture=np.nan_to_num(capture)
    cells['capture']=capture[use];cells['group']=day.astype(int)
    keep_rows=[];a_rows=[];n_rows=[];audit=[]
    for i,g in genes.iterrows():
        if not bool(g.strict_eligible):continue
        n=N.getrow(i)[:,cols].toarray().ravel();a=A.getrow(i)[:,cols].toarray().ravel()
        excluded=bad[i,ds];n[excluded]=0;a[excluded]=0
        covered=np.stack([np.bincount(ds[(n>0)&(day==v)],minlength=len(donor_levels)) for v in [False,True]])
        reads=np.bincount(ds,weights=n,minlength=len(donor_levels))
        strict=(covered[0]>=10)&(covered[1]>=10)&(reads>=100)
        paired=(covered[0]>0)&(covered[1]>0)
        n[~paired[ds]]=0;a[~paired[ds]]=0
        valid=int(strict.sum())>=20 and n.sum()>=1000
        audit.append(dict(gene_id=g.gene_id,snp_id=g.snp_id,screened_donors=int(bad[i].sum()),
                          strict_donors=int(strict.sum()),paired_donors=int(paired.sum()),eligible=valid))
        if valid:
            keep_rows.append(i);a_rows.append(a);n_rows.append(n)
    Aout=np.array(a_rows,dtype=np.int32);Nout=np.array(n_rows,dtype=np.int32)
    g=genes.iloc[keep_rows].reset_index(drop=True)
    g.to_csv(out/'genes.tsv',sep='\t',index=False);cells.to_csv(out/'cells.tsv',sep='\t',index=False)
    pd.DataFrame(audit).to_csv(out/'filter_audit.tsv',sep='\t',index=False)
    np.savez_compressed(out/'counts.npz',A=Aout,D=Nout)
    np.savetxt(out/'A.tsv.gz',Aout,fmt='%d',delimiter='\t');np.savetxt(out/'D.tsv.gz',Nout,fmt='%d',delimiter='\t')
    manifest=dict(genes=len(g),cells=len(cells),biological_donors=len(donor_levels),context='day0 versus day3',
                  total_read_site_observations=int(Nout.sum()),counts_sha256=hashlib.sha256((out/'counts.npz').read_bytes()).hexdigest(),
                  protocol_sha256=hashlib.sha256((ROOT/'benchmarks/CUOMO_PROTOCOL.md').read_bytes()).hexdigest())
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');print(json.dumps(manifest,indent=2),flush=True)

if __name__=='__main__':main()
