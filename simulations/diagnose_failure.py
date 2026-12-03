"""Replay invalid development feature(s), retaining failed bootstrap fit diagnostics."""
from dataclasses import replace
import json
from pathlib import Path
import numpy as np
import torch
from methods.novel.v1 import Model, Fit, simulate

ROOT=Path(__file__).resolve().parents[1]


def main():
    torch.set_num_threads(1)
    directory=ROOT/"simulations/results/v1_development"
    target=directory/"failure_diagnostics.json"
    if target.exists():
        raise FileExistsError("Preserve earlier failure diagnosis")
    records=[json.loads(s) for s in (directory/"raw.jsonl").read_text().splitlines()]
    failures=[]
    for record in records:
        if record["status"]!="invalid_fit":
            continue
        data,_=simulate(seed=record["seed"],donors=20,cells=25,coverage=record["coverage"],
                        effect=record["effect"],burst=record["generator"]=="burst")
        model=Model(data,nodes=25)
        null=Model(replace(data,X=data.X[:,[0]]),nodes=25)
        nfit=null.fit(starts=2)
        np.testing.assert_allclose(nfit.theta,record["raw"]["null"]["theta"],rtol=1e-10,atol=1e-10)
        rng=np.random.default_rng(record["seed"]+1)
        for draw in range(record["draws"]):
            nd=null.simulate(nfit,rng)
            nm=null.with_data(nd)
            fm=model.with_data(replace(nd,X=data.X))
            nf=nm.fit(starts=2)
            initial=np.r_[nf.beta,0.,nf.theta[1:]]
            af=fm.fit(starts=2,initial=initial)
            rawstat=2*(nf.objective-af.objective)
            if not (nf.success and af.success and rawstat>=-1e-5):
                row={"seed":record["seed"],"draw_index":draw,"raw_statistic":rawstat,
                     "null":nf.to_dict(),"full":af.to_dict()}
                # Diagnostic optimizer escalation only; original results stay immutable.
                refit_null=nm.fit(starts=5,maxiter=1000)
                refit_full=fm.fit(starts=5,maxiter=1000,initial=np.r_[refit_null.beta,0.,refit_null.theta[1:]])
                row["diagnostic_refit"]={"null":refit_null.to_dict(),"full":refit_full.to_dict()}
                failures.append(row)
                print(record["seed"],draw,nf.success,af.success,rawstat,refit_null.success,refit_full.success,flush=True)
    target.write_text(json.dumps(failures,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
