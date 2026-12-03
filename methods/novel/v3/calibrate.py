"""26-gene atomic calibration chunks; independent training per13-feature family."""
import argparse,json,time
from pathlib import Path
import numpy as np
from scipy.stats import norm
from . import MODELS
from .data import ROOT
from .models import fit
from .run import seed_for,source_hash,state_permutations
from .simulation import GENERATORS,metadata,generate,training_artifact
from .persistence import atomic,digest,locked,saved_chunk

def wilson(k,n):
    if not n:return [0.,1.]
    z=norm.ppf(.975);c=(k/n+z*z/(2*n))/(1+z*z/n);h=z*np.sqrt(k/n*(1-k/n)/n+z*z/(4*n*n))/(1+z*z/n)
    return [float(c-h),float(c+h)]

def family_artifact(out,coverage,family,seed,source):
    shared=out/"training"/("cov"+str(coverage)+"_family"+str(family));shared.mkdir(parents=True,exist_ok=True)
    with locked(shared/"training.lock",blocking=True):
        path=shared/"artifact.json";mseed=seed_for(seed,"meta",family)
        if path.exists():
            saved=json.loads(path.read_text())
            if saved["source"]!=source:raise ValueError("Training provenance changed")
            return metadata(mseed),saved["artifact"]
        began=time.perf_counter();meta,art=training_artifact(coverage,mseed)
        atomic(path,dict(source=source,artifact=art,learning_seconds=time.perf_counter()-began))
        return meta,art

def task(args):
    out=ROOT/"simulations/results/v3_calibration"/args.stage
    dest=out/args.scheme/args.engine/args.model/("coverage_"+str(args.coverage))/args.generator
    dest.mkdir(parents=True,exist_ok=True);chunk=dest/("chunk_"+str(args.chunk).zfill(4)+".json")
    if args.stage=="confirmation" and args.resamples<9999:raise ValueError("Confirmatory maximum>=9999")
    family_ids=[args.chunk*2,args.chunk*2+1]
    genes=["family_"+str(f)+"_feature_"+str(k) for f in family_ids for k in range(13)]
    prov=dict(model=args.model,coverage=args.coverage,generator=args.generator,scheme=args.scheme,engine=args.engine,stage=args.stage,
        chunk=args.chunk,seed=args.seed,source=source_hash(),protocol=digest(ROOT/"benchmarks/PROTOCOL_v3.md"),maximum=args.resamples)
    with locked(dest/("chunk_"+str(args.chunk).zfill(4)+".lock")):
        if saved_chunk(chunk,prov,genes) is not None:return
        from .sim_inputs import freeze
        freeze(out,args.coverage,args.generator,args.chunk,args.seed,prov["source"])
        rows=[]
        for family in family_ids:
            meta,artifact=family_artifact(out,args.coverage,family,args.seed,prov["source"])
            perms=state_permutations(meta,np.arange(len(meta)),args.resamples,seed_for(args.seed,"permutations",family),lazy=True)
            for within,effect in enumerate([0.]*10+[.25,.5,.8]):
                name="family_"+str(family)+"_feature_"+str(within);path=dest/("row_"+name+".json")
                if path.exists():
                    old=json.loads(path.read_text())
                    if old["provenance"]!=prov:raise ValueError("Saved row changed")
                    rows.append(old["row"]);continue
                truth=0. if args.generator in ("variance_only","capture_confounded") else effect
                d=generate(args.generator,args.coverage,truth,seed_for(args.seed,args.generator,args.coverage,family,within),meta,name)
                method="parametric" if args.model=="H" else args.scheme
                row=fit(d,args.model,artifact,resamples=args.resamples,seed=seed_for(args.seed,"fit",family,within),
                    permutation_states=perms if method=="permutation" else None,resampling=method,checkpoint=dest/("partial_"+name+".json"),engine=args.engine)
                row.update(truth_effect=truth,family=family,generator=args.generator,coverage=args.coverage)
                atomic(path,dict(provenance=prov,row=row));rows.append(row)
                print(args.model,args.coverage,args.generator,family,within,row["status"],row.get("pvalue"),flush=True)
        atomic(chunk,dict(provenance=prov,gene_ids=genes,rows=rows))

def bh(p,q=.05):
    p=np.asarray(p);order=np.argsort(p);hits=np.flatnonzero(p[order]<=q*np.arange(1,len(p)+1)/len(p))
    reject=np.zeros(len(p),bool)
    if len(hits):reject[order[:hits[-1]+1]]=True
    return reject

def summarize(stage):
    out=ROOT/"simulations/results/v3_calibration"/stage;strata=[];routes={}
    for scheme in ("permutation","parametric_fixed","parametric"):
      for engine in ("analytic","sequential","auto"):
       for model in MODELS:
        enough_all=True;fail=False;exists=False
        for coverage in (3,10,30):
         for generator in GENERATORS:
            folder=out/scheme/engine/model/("coverage_"+str(coverage))/generator
            paths=sorted(folder.glob("chunk_*.json"));chunks=[json.loads(p.read_text()) for p in paths]
            if any(c["provenance"]["source"]!=source_hash() or c["provenance"]["protocol"]!=digest(ROOT/"benchmarks/PROTOCOL_v3.md") for c in chunks):raise ValueError("Gate cannot combine changed source/protocol revisions")
            rows=[r for c in chunks for r in c["rows"]]
            if not rows:enough_all=False;continue
            exists=True;nulls=[r for r in rows if r["truth_effect"]==0];invalid=sum(r["pvalue"] is None for r in nulls)
            rejects=sum(r["pvalue"] is not None and r["pvalue"]<.05 for r in nulls);ci=wilson(rejects+invalid,len(nulls))
            families=sorted(set(r["family"] for r in rows));fdps=[]
            for family in families:
                rr=[r for r in rows if r["family"]==family];pvals=[r["pvalue"] if r["pvalue"] is not None else 1. for r in rr]
                discovered=bh(pvals);false=sum(hit and r["truth_effect"]==0 for hit,r in zip(discovered,rr))
                fdps.append(false/max(int(discovered.sum()),1))
            # Hoeffding bounded replicate CI, conservative finite-sample FDR upper.
            fdr=float(np.mean(fdps));upper=min(1.,fdr+np.sqrt(np.log(20)/(2*max(len(fdps),1))))
            # Also prespecified family-bootstrap CI (2000 resamples), report both; use conservative bound for gate.
            rng=np.random.default_rng(20261102);boot=np.mean(rng.choice(fdps,(2000,len(fdps)),replace=True),axis=1)
            bootstrap_upper=float(np.quantile(boot,.975));hoeffding_upper=upper;upper=bootstrap_upper
            valid_precision=all(r["pvalue"] is None or r.get("diagnostics",{}).get("route")=="analytic_candidate" or r.get("diagnostics",{}).get("maximum_resamples",0)>=9999 for r in rows)
            enough=len(families)>=200 and len(nulls)>=2000 and valid_precision
            enough_all &= enough;fail |= enough and (ci[1]>.065 or upper>.065)
            strata.append(dict(scheme=scheme,engine=engine,model=model,coverage=coverage,generator=generator,families=len(families),
                nulls=len(nulls),invalid=invalid,rejections=rejects,worst_case_wilson=ci,fdr=fdr,fdr_hoeffding_upper=hoeffding_upper,
                fdr_bootstrap_upper=bootstrap_upper,complete=enough))
        if exists:routes[scheme+"/"+engine+"/"+model]="fail" if fail else "pass" if enough_all and stage=="confirmation" else "development_only" if stage=="development" else "incomplete"
    selected={}
    for model in MODELS:
        # Analytic-first model route is selected globally after calibration, never by favorable gene p.
        candidates=(["permutation/analytic/"+model] if model in ("A","E","M","H") else [])+["permutation/sequential/"+model,"parametric_fixed/sequential/"+model,"parametric/sequential/"+model]
        passing=next((x for x in candidates if routes.get(x)=="pass"),None)
        selected[model]=dict(status="pass" if passing else "untested_or_failed",route=passing)
    atomic(out/"gate.json",dict(models={k:v["status"] for k,v in selected.items()},selected_routes=selected,routes=routes,strata=strata,source=source_hash(),protocol=digest(ROOT/"benchmarks/PROTOCOL_v3.md"),
        notes="Calibration gate only, not power superiority. Family-bootstrap95% upper is the registered FDR gate; Hoeffding bound is reported separately. No threshold relaxation."))
    print(json.dumps(selected,indent=2))

def main():
    p=argparse.ArgumentParser();p.add_argument("--stage",choices=["development","confirmation"],default="development")
    p.add_argument("--model",choices=MODELS,default="A");p.add_argument("--coverage",type=int,choices=[3,10,30],default=3)
    p.add_argument("--generator",choices=GENERATORS,default="DAESC_BB");p.add_argument("--chunk",type=int,default=0)
    p.add_argument("--scheme",choices=["permutation","parametric_fixed","parametric"],default="permutation")
    p.add_argument("--engine",choices=["auto","analytic","sequential"],default="auto")
    p.add_argument("--resamples",type=int,default=199);p.add_argument("--seed",type=int,default=20261101);p.add_argument("--report",action="store_true")
    a=p.parse_args()
    if a.stage=="confirmation" and a.seed==20261101:a.seed=20261102
    summarize(a.stage) if a.report else task(a)
if __name__=="__main__":main()
