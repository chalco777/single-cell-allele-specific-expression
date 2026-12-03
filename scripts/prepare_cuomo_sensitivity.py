"""Frozen donor splits and read downsampling; no outcome-model p-value selection."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'data/processed/cuomo/benchmark_day0_day3'

def eligible(D,m):
    codes=pd.Categorical(m.donor).codes;nd=len(np.unique(codes));group=m.group.to_numpy()
    result=[]
    for n in D:
        covered=np.stack([np.bincount(codes[(n>0)&(group==v)],minlength=nd) for v in (0,1)])
        reads=np.bincount(codes,weights=n,minlength=nd)
        result.append(np.sum((covered[0]>=10)&(covered[1]>=10)&(reads>=100)))
    result=np.array(result)
    return (result>=20)&(D.sum(1)>=1000),result

def main():
    d=np.load(P/'counts.npz');A=d['A'];D=d['D']
    m=pd.read_csv(P/'cells.tsv',sep='\t');g=pd.read_csv(P/'genes.tsv',sep='\t')
    dest=P.parent/'sensitivity';dest.mkdir(exist_ok=True)
    rng=np.random.default_rng(20261031)
    summary=[]
    for label in ['training','heldout','reads_half','reads_quarter']:
        out=dest/label;out.mkdir(exist_ok=True)
        if label in ('training','heldout'):
            keep=m.split.eq(label).to_numpy();a=A[:,keep].copy();n=D[:,keep].copy();meta=m.loc[keep].reset_index(drop=True)
        else:
            probability=.5 if label=='reads_half' else .25
            a=rng.binomial(A,probability).astype(np.int32)
            n=a+rng.binomial(D-A,probability).astype(np.int32);meta=m.copy()
        valid,nd=eligible(n,meta)
        pd.DataFrame(dict(gene_id=g.gene_id,eligible=valid,strict_donors=nd)).to_csv(out/'universe_audit.tsv',sep='\t',index=False)
        # Retain the entire original universe for descriptive independent-donor replication.
        np.savez_compressed(out/'all_counts.npz',A=a,D=n)
        np.savez_compressed(out/'counts.npz',A=a[valid],D=n[valid])
        g.loc[valid].to_csv(out/'genes.tsv',sep='\t',index=False);meta.to_csv(out/'cells.tsv',sep='\t',index=False)
        np.savetxt(out/'A.tsv.gz',a[valid],fmt='%d',delimiter='\t');np.savetxt(out/'D.tsv.gz',n[valid],fmt='%d',delimiter='\t')
        record=dict(label=label,eligible_genes=int(valid.sum()),original_universe=len(g),cells=len(meta),donors=meta.donor.nunique(),seed=20261031,
                    counts_sha256=hashlib.sha256((out/'counts.npz').read_bytes()).hexdigest())
        (out/'manifest.json').write_text(json.dumps(record,indent=2)+'\n');summary.append(record)
    (dest/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':main()
