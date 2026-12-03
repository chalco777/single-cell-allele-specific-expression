"""Independent H score revision: smoke, fresh calibration, real data and gated summary."""
import argparse,concurrent.futures,hashlib,json,math,multiprocessing,os,signal,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd
from methods.novel.v3 import h_score
from methods.novel.v3.null import GeneInput
from methods.novel.v3.persistence import atomic,digest,fingerprint,locked,saved_chunk
from methods.novel.v3.run import source_hash,seed_for
from methods.novel.v3.simulation import GENERATORS,metadata,generate
from methods.novel.v3.calibrate import family_artifact,wilson,bh
import cluster.v3_pipeline as p
from functools import lru_cache
@lru_cache(maxsize=20)
def input_hash(path):return digest(Path(path)/"counts.npz")
REG=ROOT/"logs/v3/h_score_revision.json"
CAL=ROOT/"simulations/results/v3_H_score/confirmation"
VIEWS=("full",*p.VIEWS)
CASES=[(kind,view) for kind in ("pseudotime","day0_day3") for view in VIEWS]
STRATA=[(cov,gen,design,20) for design in ("continuous","binary") for cov in (3,10,30) for gen in GENERATORS]
STRATA += [(cov,gen,design,nd) for nd in (10,50) for design in ("continuous","binary") for cov in (3,30) for gen in ("H","variance_only","capture_confounded")]
# 132 fixed strata, each 200 fresh independent 13-feature families.
def files():
    return ["methods/novel/v3/h_score.py","cluster/v3_h_score.py","benchmarks/PROTOCOL_v3_H_SCORE.md"]
def current_hash():
    return fingerprint({name:digest(ROOT/name) for name in files()})
def config():
    reg=json.loads(REG.read_text());p.config()
    if reg["revision_hash"]!=current_hash() or reg["base_source"]!=source_hash():
        raise RuntimeError("H revision or frozen dependencies changed")
    return reg
def folder(kind,view):
    return p.result_root(kind,view)/"models/H_score_v1"
def _timeout(signum,frame):
    raise TimeoutError("H score observed-data fit exceeded 180 seconds; no refit bootstrap fallback")
def bounded_fit(payload):
    d,art,draws,seed,hint,provenance,path=payload
    old=signal.signal(signal.SIGALRM,_timeout)
    signal.setitimer(signal.ITIMER_REAL,h_score.MAX_GENE_SECONDS)
    try:row=h_score.fit(d,art,draws=draws,seed=seed,null_hint=hint)
    finally:
        signal.setitimer(signal.ITIMER_REAL,0);signal.signal(signal.SIGALRM,old)
    row.update(ncell=len(d.y),ndonor=len(np.unique(d.donor)),interpretation="pending_H_score_gate")
    if path:atomic(path,dict(provenance=provenance,row=row))
    return row
def real_input(kind,view):
    src=p.dataset(kind,view);aa,nn,gg,mm=p.meta_input(src)
    master=pd.read_csv(p.PRIMARY/"input/genes.tsv",sep="\t")
    mapping={name:i for i,name in enumerate(gg.gene_id)}
    return src,aa,nn,master,mm,mapping
def real_payload(kind,view,name,arrays,draws,reg,save=True):
    src,aa,nn,master,mm,mapping=arrays;out=folder(kind,view)
    prov=dict(revision=h_score.REVISION,revision_hash=reg["revision_hash"],base_source=reg["base_source"],
              input=input_hash(str(src)),model="H",kind=kind,view=view,
              maximum=draws,seed=h_score.CONFIRMATION_SEED)
    path=out/("gene_"+name+".json")
    if save and path.exists():
        old=json.loads(path.read_text())
        if old["provenance"]!=prov:raise RuntimeError("Changed H score provenance")
        return None,old["row"],prov
    pos=mapping.get(name)
    if pos is None or not np.any(nn[pos]>0):
        row=dict(gene_id=name,pvalue=None,effect=None,status="unavailable",diagnostics=dict(reason="frozen eligibility or absent in view",revision=h_score.REVISION))
        if save:atomic(path,dict(provenance=prov,row=row))
        return None,row,prov
    ix=np.flatnonzero(nn[pos]>0);r=master.loc[master.gene_id==name].iloc[0];sn=str(r.snp_id).split("_")
    line=mm.donor_long_id.to_numpy()[ix] if "donor_long_id" in mm else mm.donor.to_numpy()[ix]
    d=GeneInput(name,aa[pos,ix],nn[pos,ix],mm.donor.to_numpy()[ix],mm.state.to_numpy()[ix],
        mm.capture.to_numpy()[ix],mm.day.to_numpy()[ix],ix,sn[0],int(sn[1]),line)
    art=json.loads((p.PRIMARY/"artifacts"/("fold_"+sn[0]+".json")).read_text())
    oldpath=p.result_root(kind,view)/"models/H"/("gene_"+name+".json")
    hint=None
    if oldpath.exists():
        old=json.loads(oldpath.read_text());op=old.get("provenance",{})
        if op.get("source")==reg["base_source"] and op.get("input")==prov["input"] and old["row"].get("diagnostics",{}).get("artifact_hash")==fingerprint(art):
            hint=old["row"].get("diagnostics",{}).get("null")
    payload=(d,art,draws,seed_for(h_score.CONFIRMATION_SEED,"H-score-real",kind,view,name),hint,prov,path if save else None)
    return payload,None,prov
def real_task(index,workers=4):
    reg=config();kind,view=CASES[index%len(CASES)];shard=index//len(CASES)
    if not 0<=shard<6:raise ValueError(index)
    arrays=real_input(kind,view);master=arrays[3];out=folder(kind,view);out.mkdir(parents=True,exist_ok=True)
    print("H_SCORE_REAL",index,kind,view,"shard",shard,"workers",workers,flush=True)
    ctx=multiprocessing.get_context("spawn")
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers,mp_context=ctx) as pool:
        for chunk in range(shard,math.ceil(len(master)/25),6):
            names=master.gene_id.iloc[chunk*25:min(len(master),(chunk+1)*25)].tolist()
            final=out/f"chunk_{chunk:04d}.json"
            with locked(out/f"chunk_{chunk:04d}.lock"):
                rows={};jobs=[]
                for name in names:
                    payload,old,prov=real_payload(kind,view,name,arrays,h_score.REAL_DRAWS,reg)
                    if old is not None:rows[name]=old
                    else:jobs.append(pool.submit(bounded_fit,payload))
                for future in concurrent.futures.as_completed(jobs):
                    row=future.result();rows[row["gene_id"]]=row
                    print("H_SCORE_GENE",kind,view,row["gene_id"],row["status"],round(row.get("seconds",0),3),flush=True)
                atomic(final,dict(provenance=prov,gene_ids=names,rows=[rows[name] for name in names]))
            print("H_SCORE_CHUNK",kind,view,chunk,"done",flush=True)
def calibration_task(index):
    reg=config();coverage,gen,design,nd=STRATA[index]
    out=CAL/("stratum_"+str(index).zfill(3));out.mkdir(parents=True,exist_ok=True)
    prov=dict(revision=h_score.REVISION,revision_hash=reg["revision_hash"],base_source=reg["base_source"],
        coverage=coverage,generator=gen,design=design,donors=nd,seed=h_score.CONFIRMATION_SEED,
        training_seed=20261102,maximum=h_score.CAL_DRAWS)
    for chunk in range(100):
        final=out/f"chunk_{chunk:04d}.json"
        names=[f"family_{f}_feature_{k}" for f in (2*chunk,2*chunk+1) for k in range(13)]
        with locked(out/f"chunk_{chunk:04d}.lock"):
            if saved_chunk(final,prov,names) is not None:continue
            rows=[]
            for family in (2*chunk,2*chunk+1):
                _,art=family_artifact(p.CAL,coverage,family,20261102,reg["base_source"])
                meta=metadata(seed_for(20261102,"meta",family),donors=nd)
                if design=="binary":
                    meta["state"]=(meta.state>=.5).astype(float)
                    meta["day"]=np.where(meta.state>0,"day3","day0")
                for within,effect in enumerate([0.]*10+[.25,.5,.8]):
                    name=f"family_{family}_feature_{within}";path=out/("row_"+name+".json")
                    if path.exists():
                        saved=json.loads(path.read_text())
                        if saved["provenance"]!=prov:raise RuntimeError("Calibration provenance changed")
                        rows.append(saved["row"]);continue
                    truth=0. if gen in ("variance_only","capture_confounded") else effect
                    d=generate(gen,coverage,truth,seed_for(h_score.CONFIRMATION_SEED,"H-score-confirm",gen,coverage,design,nd,family,within),meta,name)
                    row=bounded_fit((d,art,h_score.CAL_DRAWS,
                        seed_for(h_score.CONFIRMATION_SEED,"H-score-multiplier",index,family,within),None,None,None))
                    row.update(truth_effect=truth,family=family,generator=gen,coverage=coverage,design=design,donors=nd)
                    atomic(path,dict(provenance=prov,row=row));rows.append(row)
            atomic(final,dict(provenance=prov,gene_ids=names,rows=rows))
        print("H_SCORE_CAL",index,coverage,gen,design,nd,chunk,"done",flush=True)
def gate():
    reg=config();strata=[];all_pass=True
    for index,(cov,gen,design,nd) in enumerate(STRATA):
        paths=sorted((CAL/("stratum_"+str(index).zfill(3))).glob("chunk_*.json"))
        rows=[]
        for path in paths:
            d=json.loads(path.read_text())
            if d["provenance"]["revision_hash"]!=reg["revision_hash"]:raise RuntimeError("Mixed revision calibration")
            rows.extend(d["rows"])
        nulls=[r for r in rows if r["truth_effect"]==0]
        invalid=sum(r.get("pvalue") is None for r in nulls)
        rejected=sum(r.get("pvalue") is not None and r["pvalue"]<.05 for r in nulls)
        ci=wilson(rejected+invalid,len(nulls))
        families=sorted(set(r["family"] for r in rows));fdp=[];power=[]
        for family in families:
            rr=[r for r in rows if r["family"]==family]
            # Invalid null outcomes counted as rejections in the worst-case gate.
            pp=[(0. if r["truth_effect"]==0 else 1.) if r.get("pvalue") is None else r["pvalue"] for r in rr]
            hit=bh(pp);fdp.append(sum(bool(h) and r["truth_effect"]==0 for h,r in zip(hit,rr))/max(int(hit.sum()),1))
            alt=[(bool(h) and r.get("pvalue") is not None) for h,r in zip(hit,rr) if r["truth_effect"]>0]
            if alt:power.append(float(np.mean(alt)))
        upper=1.
        if fdp:
            rng=np.random.default_rng(seed_for(h_score.CONFIRMATION_SEED,"H-score-gate",index))
            boot=np.mean(rng.choice(fdp,(2000,len(fdp)),replace=True),axis=1)
            upper=float(np.quantile(boot,.975))
        complete=len(paths)==100 and len(families)==200 and len(nulls)>=2000 and len(rows)==2600
        passed=complete and ci[1]<=.065 and upper<=.065
        all_pass &= passed
        strata.append(dict(index=index,coverage=cov,generator=gen,design=design,donors=nd,
            attempted=len(rows),nulls=len(nulls),invalid=invalid,rejections=rejected,
            type1_worst_case_wilson=ci,fdr_worst_case_mean=float(np.mean(fdp)) if fdp else None,
            fdr_bootstrap_upper=upper,descriptive_power=float(np.mean(power)) if power else None,
            complete=complete,pass_gate=passed))
    result=dict(revision=h_score.REVISION,revision_hash=reg["revision_hash"],
        status="pass" if all_pass else "failed" if all(x["complete"] for x in strata) else "incomplete",
        criteria=dict(type1_wilson_95_upper=.065,fdr_family_bootstrap_95_upper=.065),
        confirmation_seed=h_score.CONFIRMATION_SEED,strata=strata,
        superiority="not tested; new-count paired baseline power comparisons are unavailable",
        valid_scope="independent donors and H score approximation; empirical gate is not a universal finite-sample guarantee")
    atomic(CAL/"gate.json",result)
    print("H_SCORE_GATE",result["status"],"passing",sum(x["pass_gate"] for x in strata),"/",len(strata),flush=True)
def smoke():
    reg=config();jobs=[];descriptions=[]
    # The two previously blocking genes and ordinary completed genes in each view.
    for view in ("reads_half","reads_quarter"):
        arrays=real_input("day0_day3",view)
        names=["ENSG00000140545",*arrays[3].gene_id.iloc[:2].tolist()]
        for name in names:
            payload,old,_=real_payload("day0_day3",view,name,arrays,h_score.REAL_DRAWS,reg,save=False)
            if payload:
                jobs.append(payload);descriptions.append(dict(kind="real",view=view,gene=name))
    # Independent development outcomes, separate from untouched confirmation seed.
    _,art=family_artifact(p.CAL,3,0,20261102,reg["base_source"])
    for index in range(20):
        gen=("H","variance_only","capture_confounded","DAESC_Mix")[index%4]
        meta=metadata(seed_for(20261103,"H-score-development",index))
        d=generate(gen,3,0.,seed_for(20261103,"H-score-development-counts",index),meta,"dev_"+str(index))
        jobs.append((d,art,9999,seed_for(20261103,"H-score-dev-mult",index),None,None,None))
        descriptions.append(dict(kind="development",generator=gen,gene=d.gene_id))
    with concurrent.futures.ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context("spawn")) as pool:
        rows=list(pool.map(bounded_fit,jobs))
    results=[dict(case=case,row=row) for case,row in zip(descriptions,rows)]
    ok=all(r["pvalue"] is not None for r in rows[:len(jobs)-20])
    atomic(ROOT/"logs/v3/h_score_smoke.json",dict(revision_hash=reg["revision_hash"],ok=ok,results=results))
    for result in results:
        row=result["row"];print("H_SCORE_SMOKE",json.dumps(dict(case=result["case"],status=row["status"],pvalue=row.get("pvalue"),seconds=row.get("seconds"),diagnostics=row.get("diagnostics",{}).get("error"))),flush=True)
    print("H_SCORE_SMOKE_DONE",ok,flush=True)
    if not ok:raise RuntimeError("At least one targeted real gene failed the H replacement smoke")
def summary():
    reg=config();gatepath=CAL/"gate.json"
    g=json.loads(gatepath.read_text()) if gatepath.exists() else dict(status="incomplete")
    passed=g["status"]=="pass"
    # Original models are summarized by their unchanged writer; H legacy outcomes
    # are explicitly superseded and never combined with the new revision.
    p.MODELS=tuple(m for m in p.MODELS if m!="H")
    snap,_=p.scheduler_snapshot();_,blocked=p.protected_frontier(snap)
    p.write_summary(snap,blocked)
    out=p.PRIMARY/"summary";comp=json.loads((out/"completeness.json").read_text())
    comparison=pd.read_csv(out/"model_comparison.csv").to_dict("records")
    records=[]
    for kind,view in CASES:
        paths=sorted(folder(kind,view).glob("chunk_*.json"));rows=[]
        for path in paths:
            d=json.loads(path.read_text())
            if d["provenance"]["revision_hash"]!=reg["revision_hash"]:raise RuntimeError("Mixed real H revision")
            rows.extend(d["rows"])
        key="H_score/"+kind+"/"+view;stat=dict(done=len(paths),total=109)
        comp["stages"][key]=stat
        if len(paths)!=109:comp["missing"][key]=stat
        if rows:
            from scipy.stats import false_discovery_control
            df=pd.DataFrame([dict(gene_id=r["gene_id"],pvalue=r.get("pvalue"),status=r["status"],seconds=r.get("seconds"),p_mc_lower=r.get("diagnostics",{}).get("test",{}).get("monte_carlo_interval",[None,None])[0],p_mc_upper=r.get("diagnostics",{}).get("test",{}).get("monte_carlo_interval",[None,None])[1]) for r in rows])
            pp=df.pvalue.fillna(1.).to_numpy(float)
            df["qvalue_candidate"]=false_discovery_control(pp,method="bh")
            df["qvalue_by_candidate"]=false_discovery_control(pp,method="by")
            df["qvalue_validated"]=df.qvalue_candidate if passed else np.nan
            df["discovery"]=(df.qvalue_candidate<=.05)&df.pvalue.notna()&passed
            df["interpretation"]="H_score_gate_pass" if passed else "unvalidated_do_not_call_discoveries"
            df.to_csv(out/(kind+"_"+view+"_H_score_v1.csv"),index=False)
            rec=dict(model="H_score_v1",benchmark=kind,view=view,attempted=len(rows),
                valid=int(df.pvalue.notna().sum()),gate=g["status"],discoveries=int(df.discovery.sum()) if passed else None)
            records.append(rec)
            if view=="full":comparison.append(rec)
    comp["H_revision"]=dict(revision=h_score.REVISION,gate=g["status"],gate_path=str(gatepath.relative_to(ROOT)),legacy_H="superseded; preserved separately; never validated by this gate",counts=records)
    comp["complete"]=bool(comp["complete"] and not comp["missing"])
    atomic(out/"completeness.json",comp)
    pd.DataFrame(comparison).to_csv(out/"model_comparison.csv",index=False)
    report=(ROOT/"REPORT.md").read_text()
    import re
    report=re.sub(r"Complete: (True|False)", "Complete: "+str(comp["complete"]),report)
    report+="\n\n## H dynamic-dispersion score revision\n\nRevision: "+h_score.REVISION+". Gate: "+g["status"]+".\n\n"
    report+="H retains state-dependent dispersion under the mean null, common spline and heterogeneous donor-slope alternatives. Draws perturb nuisance-adjusted donor scores; no count resimulation or nuisance refit in bootstrap draws. The reference is asymptotic and requires independent donors.\n\n"
    report+=pd.DataFrame(records).to_csv(index=False)
    report+="\nLegacy H is superseded; its completed genes and stalled checkpoints remain preserved. H score candidate p-values remain unvalidated unless every fresh confirmation stratum passes unchanged type-I/FDR thresholds. No superiority claim: paired baselines on the new confirmation counts have not been computed.\n"
    (ROOT/"REPORT.md").write_text(report);(out/"REPORT_v3.md").write_text(report)
    atomic(CAL/"summary.json",dict(gate=g["status"],records=records,compute_complete=comp["complete"],revision=h_score.REVISION))
    print("H_SCORE_SUMMARY",g["status"],"compute_complete",comp["complete"],flush=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["smoke","calibration","real","gate","summary","verify"])
    args=ap.parse_args();os.chdir(ROOT)
    if args.stage=="verify":print(json.dumps(config(),indent=2));return
    config()
    if args.stage=="smoke":smoke()
    elif args.stage=="calibration":calibration_task(int(os.environ["SLURM_ARRAY_TASK_ID"]))
    elif args.stage=="real":real_task(int(os.environ["SLURM_ARRAY_TASK_ID"]))
    elif args.stage=="gate":gate()
    else:summary()
if __name__=="__main__":main()
