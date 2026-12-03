"""Prespecified v2 synthetic calibration with shared cell metadata and retained failures."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path
import time

os.environ.setdefault("OMP_NUM_THREADS","1");os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
import pandas as pd
import torch
from methods.novel.v1 import Fit,Model,simulate
from methods.novel.v2 import AdaptiveModel,likelihood_ratio_test
from methods.novel.v2.fast import WarmAdaptiveModel,fast_lrt

ROOT=Path(__file__).resolve().parents[1]


def generate(coverage,families):
    design,_=simulate(seed=20261030+coverage,donors=20,cells=25,coverage=coverage,effect=0,bias=0,ambient=0)
    features=[];ys=[];ns=[]
    generator=Model(design)
    for family in range(families):
        for within,effect in enumerate([0.]*10+[.25,.5,.8]):
            seed=20261030+coverage*100000+family*100+within
            rng=np.random.default_rng(seed)
            counts=rng.poisson(coverage*np.exp(-.25*design.capture))
            d=replace(design,y=np.zeros_like(counts),n=counts)
            truth=Fit(np.array([]),np.array([0.,effect]),20.,.4,np.array([np.log(.15/.85),.6]),
                      np.nan,np.nan,True,"simulation truth",0.,[],0.,[])
            draw=generator.with_data(d).simulate(truth,rng)
            ys.append(draw.y);ns.append(draw.n)
            features.append(dict(feature_id=f"sim_cov{coverage}_family{family}_feature{within}",family=family,
                                 effect=effect,seed=seed,coverage=coverage))
    return design,np.array(ys,dtype=np.int32),np.array(ns,dtype=np.int32),pd.DataFrame(features)


def fit_feature(payload):
    meta,y,n,X,donor,capture=payload
    torch.set_num_threads(1)
    from methods.novel.v1 import Counts
    d=Counts(y,n,X,donor,capture=capture)
    began=time.perf_counter()
    try:
        fit=fast_lrt(WarmAdaptiveModel(d,nodes=15),[1],starts=2,maxiter=300,check_nodes=25)
        return dict(**meta,status=fit["status"],pvalue=fit["pvalue"],seconds=time.perf_counter()-began,
                    beta=fit["full"]["beta"][1],details=fit)
    except Exception as e:
        return dict(**meta,status="error",pvalue=None,seconds=time.perf_counter()-began,error=repr(e))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--families",type=int,default=200)
    parser.add_argument("--workers",type=int,default=10)
    parser.add_argument("--out",default="simulations/results/v2_calibration")
    args=parser.parse_args();out=ROOT/args.out;out.mkdir(parents=True,exist_ok=True)
    began=time.perf_counter()
    manifest=dict(args=vars(args),seed=20261030,
       model_sha256=hashlib.sha256((ROOT/"methods/novel/v2/model.py").read_bytes()).hexdigest(),
       likelihood_sha256=hashlib.sha256((ROOT/"methods/novel/v1/model.py").read_bytes()).hexdigest(),
       fast_implementation_sha256=hashlib.sha256((ROOT/"methods/novel/v2/fast.py").read_bytes()).hexdigest(),
       protocol_sha256=hashlib.sha256((ROOT/"benchmarks/CUOMO_PROTOCOL.md").read_bytes()).hexdigest())
    manifest_path=out/"design.json"
    if manifest_path.exists():
        saved=json.loads(manifest_path.read_text())
        for key in ("seed","model_sha256","likelihood_sha256","fast_implementation_sha256","protocol_sha256"):
            if saved[key]!=manifest[key]:raise ValueError(f"Frozen provenance mismatch: {key}")
        if saved["args"]["families"]!=args.families:raise ValueError("Family count changed")
    else:manifest_path.write_text(json.dumps(manifest,indent=2)+"\n")
    for coverage in (3,10,30):
        dest=out/f"coverage_{coverage}";dest.mkdir(exist_ok=True)
        if (dest/"counts.npz").exists():
            from methods.novel.v1 import Counts
            saved=np.load(dest/"counts.npz")
            y,n=saved["A"],saved["D"]
            design=Counts(np.zeros(y.shape[1],dtype=int),n[0],saved["X"],saved["donor"],capture=saved["capture"])
            features=pd.read_csv(dest/"features.tsv",sep="\t")
            if len(features)!=args.families*13 or y.shape!=n.shape or y.shape[0]!=len(features):
                raise ValueError("Incomplete frozen simulation input")
            if not np.all((y>=0)&(y<=n)):raise ValueError("Invalid frozen counts")
            cells=pd.read_csv(dest/"cells.tsv",sep="\t")
            if not (np.array_equal(cells.donor_id,design.donor) and np.allclose(cells.group,design.X[:,1]) and np.allclose(cells.capture,design.capture)):
                raise ValueError("Frozen cell metadata mismatch")
        else:
            design,y,n,features=generate(coverage,args.families)
            features.to_csv(dest/"features.tsv",sep="\t",index=False)
            pd.DataFrame(dict(cell_id=np.arange(len(design.y)),donor_id=design.donor,group=design.X[:,1],
                              capture=design.capture)).to_csv(dest/"cells.tsv",sep="\t",index=False)
            np.savez_compressed(dest/"counts.npz",A=y,D=n,X=design.X,donor=design.donor,capture=design.capture)
            np.savetxt(dest/"A.tsv.gz",y,fmt="%d",delimiter="\t");np.savetxt(dest/"D.tsv.gz",n,fmt="%d",delimiter="\t")
        completed={}
        path=dest/"novel.jsonl"
        if path.exists():
            completed={r['feature_id']:r for r in map(json.loads,path.read_text().splitlines())}
        if len(completed)!=len(path.read_text().splitlines()) if path.exists() else False:
            raise ValueError("Duplicate saved simulation rows")
        if not set(completed)<=set(features.feature_id):raise ValueError("Foreign saved feature")
        todo=[(row,y[i],n[i],design.X,design.donor,design.capture) for i,row in enumerate(features.to_dict('records')) if row['feature_id'] not in completed]
        with path.open("a") as handle,ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures=[pool.submit(fit_feature,item) for item in todo]
            for i,future in enumerate(as_completed(futures),1):
                r=future.result()
                handle.write(json.dumps(r,allow_nan=False)+"\n");handle.flush();os.fsync(handle.fileno())
                if i%25==0:print(f"coverage {coverage}: {i}/{len(todo)} remaining-fit batch complete",flush=True)
        rows=[json.loads(s) for s in path.read_text().splitlines()]
        pd.DataFrame([{k:v for k,v in r.items() if k!='details'} for r in rows]).to_csv(dest/"novel.csv",index=False)
        print(f"coverage {coverage}: done {len(rows)}",flush=True)
    (out/"completed.json").write_text(json.dumps(dict(seconds=time.perf_counter()-began),indent=2)+"\n")


if __name__=='__main__':main()
