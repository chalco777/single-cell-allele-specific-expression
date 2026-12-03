"""Common-count primary run for author scDALI or the candidate/ablation model."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import time
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
import pandas as pd

def clean_json(value):
    if isinstance(value,dict):return {k:clean_json(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [clean_json(v) for v in value]
    if isinstance(value,(float,np.floating)) and not np.isfinite(value):return None
    return value


def one(payload):
    gene,y,n,group,donor,capture,method=payload
    began=time.perf_counter()
    try:
        if method=='scdali':
            from scdali import run_tests
            # scDALI adds its intercept; omit one donor level to retain identifiable nuisance design.
            X=pd.get_dummies(pd.Categorical(donor),drop_first=True).to_numpy(dtype=float)
            native=run_tests(A=y[:,None],D=n[:,None],X=X,cell_state=group[:,None].astype(float),model='scDALI-Het',n_cores=1)
            result=dict(pvalue=float(np.asarray(native['pvalues']).ravel()[0]),status='native scDALI-Het')
        else:
            import torch
            from methods.novel.v1 import Counts
            from methods.novel.v2.numpy_engine import NumpyAdaptiveModel,numpy_lrt
            torch.set_num_threads(1)
            data=Counts(y,n,np.column_stack([np.ones(len(y)),group]),donor,capture=capture)
            model=NumpyAdaptiveModel(data,nodes=15,fit_dropout=method!='novel_bb_ablation')
            native=numpy_lrt(model,[1],starts=2,maxiter=400,check_nodes=35)
            result=dict(pvalue=native['pvalue'],status=native['status'],beta=native['full']['beta'][1],details=native)
    except Exception as e:
        result=dict(pvalue=None,status='error',error=repr(e))
    return dict(gene_id=gene,seconds=time.perf_counter()-began,ncell=len(y),ndonor=len(np.unique(donor)),**result)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input');parser.add_argument('output');parser.add_argument('method',choices=['scdali','novel','novel_bb_ablation'])
    parser.add_argument('--workers',type=int,default=8);parser.add_argument('--limit',type=int)
    parser.add_argument('--priority',help='TSV with original one-based index column; only changes task order')
    args=parser.parse_args();dest=Path(args.output);dest.mkdir(parents=True,exist_ok=True)
    d=np.load(Path(args.input)/'counts.npz');A=d['A'];D=d['D']
    m=pd.read_csv(Path(args.input)/'cells.tsv',sep='\t')
    gene_path=Path(args.input)/'genes.tsv'
    if not gene_path.exists():gene_path=Path(args.input)/'features.tsv'
    g=pd.read_csv(gene_path,sep='\t')
    donor_col='donor' if 'donor'in m else 'donor_id';gene_col='gene_id' if 'gene_id'in g else 'feature_id'
    path=dest/(args.method+'.jsonl');done={}
    if path.exists():
        saved=[json.loads(line) for line in path.read_text().splitlines()]
        done={x['gene_id']:x for x in saved}
        if len(saved)!=len(done) or not set(done)<=set(g[gene_col]):raise ValueError('Duplicate/foreign result rows')
    tasks=[]
    for i in range(min(len(g),args.limit or len(g))):
        gene=g.iloc[i][gene_col]
        if gene in done:continue
        keep=D[i]>0
        tasks.append((gene,A[i,keep],D[i,keep],m.group.to_numpy()[keep],m[donor_col].to_numpy()[keep],m.capture.to_numpy()[keep],args.method))
    if args.priority:
        priority=set(pd.read_csv(args.priority,sep='\t')['gene_id'])
        tasks.sort(key=lambda item:item[0] not in priority)
    start=time.perf_counter()
    with path.open('a') as handle,ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(one,item) for item in tasks]
        for i,future in enumerate(as_completed(futures),1):
            r=future.result()
            handle.write(json.dumps(clean_json(r),allow_nan=False)+'\n');handle.flush();os.fsync(handle.fileno())
            if i%10==0:print(args.method,i,'/',len(tasks),'finished',flush=True)
    rows=[json.loads(s) for s in path.read_text().splitlines()]
    pd.DataFrame([{k:v for k,v in r.items() if k!='details'} for r in rows]).to_csv(dest/(args.method+'.csv'),index=False)
    (dest/(args.method+'_runtime.json')).write_text(json.dumps(dict(elapsed_seconds=time.perf_counter()-start,workers=args.workers,completed=len(rows)),indent=2)+'\n')


if __name__=='__main__':main()
