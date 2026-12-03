"""Rerun proposed methods on restored real inputs, without editing saved results."""
import argparse,hashlib,json,os,signal,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
os.environ.setdefault("OMP_NUM_THREADS","1")
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
import pandas as pd
from methods.novel.v3 import MODELS
from methods.novel.v3.data import gene_input
from methods.novel.v3.run import seed_for,state_permutations
from methods.novel.v3.persistence import atomic
def timeout(signum,frame): raise TimeoutError("H per-gene wall budget exceeded")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--model",choices=MODELS,required=True)
    select=p.add_mutually_exclusive_group()
    select.add_argument("--index",type=int)
    select.add_argument("--gene")
    p.add_argument("--start",type=int,default=0);p.add_argument("--stop",type=int)
    p.add_argument("--secondary",action="store_true")
    p.add_argument("--resamples",type=int,default=99999)
    p.add_argument("--development",action="store_true")
    p.add_argument("--output",default="results/recomputed/model_fits")
    args=p.parse_args()
    if args.resamples<1 or (args.resamples<99999 and not args.development):
        p.error("Real reruns need >=99999 resamples; use --development for reduced-budget examples.")
    src=ROOT/("data/processed/cuomo/benchmark_day0_day3" if args.secondary else "benchmarks/results/cuomo_pseudotime/input")
    with np.load(src/"counts.npz") as counts: a=counts["A"];n=counts["D"]
    genes=pd.read_csv(src/"genes.tsv",sep="\t");meta=pd.read_csv(src/"cells.tsv",sep="\t")
    if "state" not in meta:meta["state"]=meta.group.astype(float)
    arrays=a,n,genes,meta
    if args.gene:
        indices=np.flatnonzero(genes.gene_id.eq(args.gene))
        if len(indices)!=1:p.error("Gene ID not uniquely present.")
    elif args.index is not None:indices=[args.index]
    else:indices=range(args.start,args.stop if args.stop is not None else args.start+1)
    if any(i<0 or i>=len(genes) for i in indices):p.error("Gene index outside input universe.")
    kind="day0_day3" if args.secondary else "pseudotime"
    output=ROOT/args.output/kind/args.model;output.mkdir(parents=True,exist_ok=True)
    for i in indices:
        d=gene_input(int(i),arrays,secondary=args.secondary);name=d.gene_id
        path=output/(name+".json")
        if path.exists():raise FileExistsError("Choose another --output to rerun "+str(path))
        artifact=json.loads((ROOT/"benchmarks/results/cuomo_pseudotime/artifacts"/("fold_"+d.chromosome+".json")).read_text())
        started=time.perf_counter()
        if args.model=="H":
            from methods.novel.v3.h_score import fit,MAX_GENE_SECONDS
            signal.signal(signal.SIGALRM,timeout);signal.setitimer(signal.ITIMER_REAL,MAX_GENE_SECONDS)
            try:
                row=fit(d,artifact,draws=args.resamples,seed=seed_for(20261104,"H-score-real",kind,"full",name))
            except TimeoutError as exc:
                row=dict(gene_id=name,pvalue=None,effect=None,status="unavailable",diagnostics=dict(error=str(exc)))
            finally:signal.setitimer(signal.ITIMER_REAL,0)
        elif args.model in ("J","O"):
            from methods.novel.v3.jo_fast import fit
            row=fit(d,args.model,artifact)
        else:
            from methods.novel.v3.models import fit
            row=fit(d,args.model,artifact,resamples=args.resamples,seed=seed_for(20261101,name),
                permutation_states=state_permutations(meta,d.cell_index,args.resamples,20261101,lazy=True),
                resampling="permutation",engine="auto",checkpoint=output/(name+".partial.json"))
        row["public_rerun"]=dict(model=args.model,benchmark=kind,index=int(i),development=args.development,
            maximum_resamples=args.resamples,elapsed=time.perf_counter()-started,
            inference="Fresh rerun; interpret with empirical mechanism-specific calibration.",
            source_sha256={str(q.relative_to(ROOT)):hashlib.sha256(q.read_bytes()).hexdigest()
                for q in (ROOT/"methods/novel/v3").glob("*.py")})
        atomic(path,row);print(name,row["status"],row.get("pvalue"),flush=True)
if __name__=="__main__":main()
