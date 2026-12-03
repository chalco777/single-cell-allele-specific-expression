"""Native scDALI in its Python3.9 prefix; no imports of the Python3.12 v3 likelihood."""
import argparse,json,time,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from .persistence import atomic,digest,locked,saved_chunk
ROOT=Path(__file__).resolve().parents[3]
def main():
    p=argparse.ArgumentParser();p.add_argument("--chunk",type=int,default=0);p.add_argument("--variant",choices=["linear","rbf"],default="linear")
    p.add_argument("--input",default="benchmarks/results/cuomo_pseudotime/input");p.add_argument("--output",default="benchmarks/results/cuomo_pseudotime/baselines");p.add_argument("--limit",type=int)
    args=p.parse_args();src=ROOT/args.input;out=ROOT/args.output/("scdali_"+args.variant);out.mkdir(parents=True,exist_ok=True)
    z=np.load(src/"counts.npz");a=z["A"];n=z["D"];g=pd.read_csv(src/"genes.tsv",sep="\t");m=pd.read_csv(src/"cells.tsv",sep="\t")
    indices=list(range(args.chunk*25,min(len(g),(args.chunk+1)*25)))
    if args.limit:indices=indices[:args.limit]
    genes=g.gene_id.iloc[indices].tolist();prov=dict(input=digest(src/"counts.npz"),variant=args.variant,source=digest(__file__))
    path=out/("chunk_"+str(args.chunk).zfill(4)+".json")
    from scdali import run_tests
    with locked(out/("chunk_"+str(args.chunk).zfill(4)+".lock")):
        if saved_chunk(path,prov,genes) is not None:return
        rows=[]
        for i in indices:
            checkpoint=out/("gene_"+str(g.iloc[i].gene_id)+".json")
            if checkpoint.exists():
                old=json.loads(checkpoint.read_text())
                if old["provenance"]!=prov:raise ValueError("Native checkpoint changed")
                rows.append(old["row"]);continue
            keep=n[i]>0;t=m.state.to_numpy()[keep];donor=m.donor.to_numpy()[keep]
            x=pd.get_dummies(pd.Categorical(donor),drop_first=True).to_numpy(float)
            e=t[:,None]
            if args.variant=="rbf":
                e=np.column_stack([np.exp(-.5*((t-c)/.2)**2) for c in np.linspace(0,1,10)])
            began=time.perf_counter()
            try:
                native=run_tests(A=a[i,keep,None],D=n[i,keep,None],X=x,cell_state=e,model="scDALI-Het",n_cores=1)
                pv=float(np.asarray(native["pvalues"]).ravel()[0])
                if not np.isfinite(pv) or not 0<=pv<=1:raise ValueError("Invalid native p-value")
                row=dict(gene_id=str(g.iloc[i].gene_id),pvalue=pv,status="native scDALI-Het",seconds=time.perf_counter()-began)
            except Exception as err:row=dict(gene_id=str(g.iloc[i].gene_id),pvalue=None,status="error",error=repr(err))
            atomic(checkpoint,dict(provenance=prov,row=row));rows.append(row);print(row,flush=True)
        atomic(path,dict(provenance=prov,gene_ids=genes,rows=rows))
if __name__=="__main__":main()
