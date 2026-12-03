"""Unattended v3 workflow: concurrent computation, interpretation gates, bounded retries."""
import argparse,concurrent.futures,datetime,hashlib,json,math,os,re,shutil,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import numpy as np
import pandas as pd
from methods.novel.v3 import MODELS
from methods.novel.v3.persistence import atomic,digest,fingerprint,locked,saved_chunk
from methods.novel.v3.run import source_hash,seed_for,state_permutations
from methods.novel.v3.null import GeneInput
from methods.novel.v3.models import fit
from methods.novel.v3.simulation import GENERATORS
PRIMARY=ROOT/"benchmarks/results/cuomo_pseudotime"
SECONDARY=ROOT/"benchmarks/results/cuomo_day0_day3_v3"
CAL=ROOT/"simulations/results/v3_calibration/confirmation"
REG=ROOT/"logs/v3/pipeline.json"
VIEWS=("training","heldout","reads_half","reads_quarter")
VARIANTS=(("daesc_bb","linear"),("daesc_mix","linear"),("scdali","linear"),("airpart","day"),("daesc_bb","spline"),("daesc_mix","spline"),("scdali","rbf"))
PROTECTED=(1533187,1533188,1533189,1533190,1533191,1533192,1533193,1533194)

def readreg():return json.loads(REG.read_text())

def fast_jo(model):return model in ("J","O") and (ROOT/"logs/v3/jo_fast.json").exists()

def calibration_engine(model):return "analytic" if model in ("A","E","M","H") or fast_jo(model) else "sequential"
def logstep(title,body):
    text=f"\n## [{time.strftime('%Y-%m-%d %H:%M')}] {title}\n{body}\n"
    with locked(ROOT/"logs/v3/progress.lock",blocking=True):
        with (ROOT/"PROGRESS.md").open("a") as f:f.write(text)

def config():
    reg=readreg()
    if source_hash()!=reg["source"] or digest(ROOT/"benchmarks/PROTOCOL_v3.md")!=reg["protocol"]:raise RuntimeError("Frozen statistical source/protocol changed")
    for name,expected in reg.get("native_hashes",{}).items():
        if digest(ROOT/name)!=expected:raise RuntimeError("Frozen native adapter changed: "+name)
    return reg

def meta_input(path):
    path=Path(path);z=np.load(path/"counts.npz");a=z["A"];n=z["D"]
    g=pd.read_csv(path/"genes.tsv",sep="\t");m=pd.read_csv(path/"cells.tsv",sep="\t")
    if "state" not in m:m["state"]=m.group.astype(float)
    if "capture" not in m:raise ValueError("Capture metadata unavailable")
    return a,n,g,m

def dataset(kind,view="full"):
    if kind=="pseudotime":return PRIMARY/"input" if view=="full" else PRIMARY/"sensitivity"/view/"input"
    return ROOT/"data/processed/cuomo"/("benchmark_day0_day3" if view=="full" else "sensitivity/"+view)

def result_root(kind,view="full"):
    base=PRIMARY if kind=="pseudotime" else SECONDARY
    return base if view=="full" else base/"sensitivity"/view

def prepare_views():
    reg=config();a,n,g,m=meta_input(PRIMARY/"input")
    for k,view in enumerate(VIEWS):
        out=dataset("pseudotime",view);out.mkdir(parents=True,exist_ok=True)
        with locked(out/"prepare.lock"):
            manifest=out/"manifest.json"
            if manifest.exists():
                v=json.loads(manifest.read_text())
                if v["source_counts"]!=digest(PRIMARY/"input/counts.npz"):raise ValueError("View source changed")
                continue
            cols=np.flatnonzero(m.split.eq(view).to_numpy()) if view in ("training","heldout") else np.arange(len(m))
            mm=m.iloc[cols].copy().reset_index(drop=True);aa=a[:,cols].copy();nn=n[:,cols].copy()
            if view in ("reads_half","reads_quarter"):
                rng=np.random.default_rng(20261103+k);fraction=.5 if view=="reads_half" else .25
                yy=rng.binomial(aa,fraction).astype(np.int32);rr=rng.binomial(nn-aa,fraction).astype(np.int32);aa=yy;nn=yy+rr
            levels=np.sort(mm.donor.unique());ids=pd.Categorical(mm.donor,categories=levels).codes
            day=mm.day.to_numpy();audit=[]
            for row in range(len(g)):
                c0=np.bincount(ids[(nn[row]>0)&(day=="day0")],minlength=len(levels))
                c3=np.bincount(ids[(nn[row]>0)&(day=="day3")],minlength=len(levels))
                reads=np.bincount(ids,weights=nn[row],minlength=len(levels))
                strict=(c0>=10)&(c3>=10)&(reads>=100);paired=(c0>0)&(c3>0)
                eligible=int(strict.sum())>=20 and nn[row].sum()>=1000
                bad=~paired[ids]
                if not eligible:bad=np.ones(len(mm),bool)
                aa[row,bad]=0;nn[row,bad]=0
                audit.append(dict(gene_id=g.iloc[row].gene_id,eligible=eligible,strict_donors=int(strict.sum())))
            mm.to_csv(out/"cells.tsv",sep="\t",index=False);g.to_csv(out/"genes.tsv",sep="\t",index=False)
            pd.DataFrame(audit).to_csv(out/"eligibility.tsv",sep="\t",index=False)
            np.savez_compressed(out/"counts.tmp.npz",A=aa,D=nn);os.replace(out/"counts.tmp.npz",out/"counts.npz")
            np.savetxt(out/"A.tsv.gz",aa,fmt="%d",delimiter="\t");np.savetxt(out/"D.tsv.gz",nn,fmt="%d",delimiter="\t")
            atomic(manifest,dict(view=view,genes=len(g),cells=len(mm),eligible_genes=sum(x["eligible"] for x in audit),
                seed=20261103+k,source_counts=digest(PRIMARY/"input/counts.npz"),counts_sha256=digest(out/"counts.npz"),
                source=reg["source"],protocol=reg["protocol"],zero_rows="unavailable, frozen denominator retained"))
    logstep("Pseudotime sensitivity inputs ready","- **Did:** Prepared discovery/heldout donors and allele-wise half/quarter read thinning in new paths.\n- **Why:** Execute requested pseudotime replication/downsampling with the original donor split and eligibility rules.\n- **Model/biology/statistics:** Frozen2707-gene denominator; ineligible genes have zero counts/unavailable outcomes, not silently dropped. Cross-gene artifacts use discovery genes/donors; F strict replication caveat retained.\n- **Result:** Four immutable views prepared; protected day0/day3 sensitivities untouched.\n- **Next:** Concurrent sensitivity model/native tasks.")

def retry(path,work,validate):
    """At most three attempts; interrupted attempts are counted on disk."""
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    if validate():return True
    with locked(str(path)+".lock",blocking=True):
        if validate():return True
        state=json.loads(path.read_text()) if path.exists() else dict(attempts=0,history=[])
        while state["attempts"]<3:
            state["attempts"]+=1;entry=dict(attempt=state["attempts"],job=os.getenv("SLURM_JOB_ID"),started=time.time())
            state["history"].append(entry);atomic(path,state)
            try:
                work()
                if not validate():raise RuntimeError("Chunk completeness check failed")
                entry["status"]="complete";atomic(path,state);return True
            except Exception as e:
                entry.update(status="failed",error=repr(e),ended=time.time());atomic(path,state)
                print("CHUNK RETRY",path,state["attempts"],repr(e),flush=True)
        return False

def real_chunk(payload):
    d,model,artifact,kwargs,prov,path=payload
    if fast_jo(model):
        from methods.novel.v3.jo_fast import fit as fast_fit
        from cluster.v3_jo_runner import config as fast_config
        fast_config();row=fast_fit(d,model,artifact,**kwargs)
    else:row=fit(d,model,artifact,**kwargs)
    row["ncell"]=len(d.y);row["ndonor"]=len(np.unique(d.donor))
    row["interpretation"]="pending_calibration";atomic(path,dict(provenance=prov,row=row));return row

def real_view(model,kind,view="full",workers=2):
    reg=config();src=dataset(kind,view);a,n,g,m=meta_input(src)
    master=pd.read_csv(PRIMARY/"input/genes.tsv",sep="\t");mapping={name:i for i,name in enumerate(g.gene_id)}
    out=result_root(kind,view)/"models"/model;out.mkdir(parents=True,exist_ok=True)
    prov=dict(source=reg["source"],protocol=reg["protocol"],model=model,kind=kind,view=view,input=digest(src/"counts.npz"),
        maximum=99999,seed=20261101,interpretation="pending_gate",artifact_source="cross-chromosome discovery fold",artifacts=fingerprint({p.name:digest(p) for p in (PRIMARY/"artifacts").glob("fold_*.json")}))
    if fast_jo(model):
        from cluster.v3_jo_runner import config as fast_config
        revision=fast_config();prov.update(fast_revision=revision["revision"],fast_source=revision["source"],fast_protocol=revision["protocol"])
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor,as_completed
    failed=[]
    for chunk in range(math.ceil(len(master)/25)):
        indices=list(range(chunk*25,min(len(master),(chunk+1)*25)));names=master.gene_id.iloc[indices].tolist()
        final=out/f"chunk_{chunk:04d}.json"
        def valid():
            return saved_chunk(final,prov,names) is not None
        def work():
            with locked(out/f"chunk_{chunk:04d}.lock"):
                if valid():return
                rows={};futures=[]
                for index,name in zip(indices,names):
                    rowpath=out/("gene_"+name+".json")
                    if rowpath.exists():
                        old=json.loads(rowpath.read_text())
                        if old["provenance"]!=prov:raise ValueError("Changed gene provenance")
                        rows[name]=old["row"];continue
                    pos=mapping.get(name)
                    if pos is None or not np.any(n[pos]>0):
                        row=dict(gene_id=name,pvalue=None,effect=None,status="unavailable",diagnostics={"reason":"failed frozen eligibility or absent in view"})
                        atomic(rowpath,dict(provenance=prov,row=row));rows[name]=row;continue
                    ix=np.flatnonzero(n[pos]>0);r=master.iloc[index];sn=str(r.snp_id).split("_")
                    line=m.donor_long_id.to_numpy()[ix] if "donor_long_id" in m else m.donor.to_numpy()[ix]
                    d=GeneInput(name,a[pos,ix],n[pos,ix],m.donor.to_numpy()[ix],m.state.to_numpy()[ix],m.capture.to_numpy()[ix],
                        m.day.to_numpy()[ix],ix,sn[0],int(sn[1]),line)
                    artifact=json.loads((PRIMARY/"artifacts"/("fold_"+sn[0]+".json")).read_text())
                    kwargs=dict(resamples=99999,seed=seed_for(20261101,name),resampling="parametric" if model=="H" else "permutation",
                        permutation_states=state_permutations(m,ix,99999,20261101,lazy=True) if model!="H" else None,
                        checkpoint=out/("partial_"+name+".json"),engine="auto")
                    futures.append((d,model,artifact,kwargs,prov,rowpath))
                with ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context("spawn")) as pool:
                    jobs=[pool.submit(real_chunk,payload) for payload in futures]
                    for future in as_completed(jobs):
                        row=future.result();rows[row["gene_id"]]=row
                ordered=[rows[name] for name in names]
                atomic(final,dict(provenance=prov,gene_ids=names,rows=ordered))
        if not retry(out/"attempts"/f"chunk_{chunk:04d}.json",work,valid):failed.append(chunk)
        print("REAL",model,kind,view,chunk,"failed" if chunk in failed else "done",flush=True)
    return failed

def native_variant(method,variant,src,raw,chunk=0,limit=None):
    raw=Path(raw);raw.mkdir(parents=True,exist_ok=True)
    env={**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","TF_NUM_INTRAOP_THREADS":"1","TF_NUM_INTEROP_THREADS":"1"}
    tag=method+"_"+variant;folder=raw/tag
    if method=="scdali":
        prefix=ROOT/".envs/cluster-scdali";env["LD_LIBRARY_PATH"]=str(prefix/"lib")+":"+env.get("LD_LIBRARY_PATH","")
        cmd=[str(prefix/"bin/python"),"-B","-m","methods.novel.v3.baseline_scdali","--input",str(src),"--output",str(raw),"--variant",variant,"--chunk",str(chunk)]
        if limit:cmd+=["--limit",str(limit)]
        subprocess.run(cmd,cwd=ROOT,env=env,check=True)
        return json.loads((folder/f"chunk_{chunk:04d}.json").read_text())["rows"]
    prefix=ROOT/".envs/cluster-main"
    stale=folder/("chunk_"+str(chunk)+".lockdir")
    if stale.exists():stale.rmdir() # outer chunk flock proves exclusive ownership; directory contains no results
    cmd=[str(prefix/"bin/Rscript"),"methods/novel/v3/baseline_native.R",method,str(chunk),variant,str(src),str(raw)]
    subprocess.run(cmd,cwd=ROOT,env=env,check=True)
    rds=folder/f"chunk_{chunk:04d}.rds";export=folder/f"chunk_{chunk:04d}.tsv"
    subprocess.run([str(prefix/"bin/Rscript"),"cluster/v3_export_native.R",str(rds),str(export)],cwd=ROOT,env=env,check=True)
    return pd.read_csv(export,sep="\t").to_dict("records")

def baseline_view(method,variant,kind="pseudotime",view="full",workers=4):
    reg=config();src=dataset(kind,view)
    if kind!="pseudotime":raise RuntimeError("Protected secondary baselines must be reused, never refitted")
    g=pd.read_csv(src/"genes.tsv",sep="\t");out=result_root(kind,view)/"baselines"/(method+"_"+variant);out.mkdir(parents=True,exist_ok=True)
    prov=dict(source=reg["source"],protocol=reg["protocol"],input=digest(src/"counts.npz"),method=method,variant=variant,view=view)
    def one(chunk):
        names=g.gene_id.iloc[chunk*25:min(len(g),(chunk+1)*25)].tolist();final=out/f"chunk_{chunk:04d}.json"
        def valid():return saved_chunk(final,prov,names) is not None
        def work():
            rows=native_variant(method,variant,src,out/"native",chunk)
            if [r["gene_id"] for r in rows]!=names:raise ValueError("Native gene order mismatch")
            atomic(final,dict(provenance=prov,gene_ids=names,rows=rows))
        return chunk,retry(out/"attempts"/f"chunk_{chunk:04d}.json",work,valid)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        results=list(pool.map(one,range(math.ceil(len(g)/25))))
    return [c for c,ok in results if not ok]

def calibration_model(model,generator,coverage,chunk):
    if fast_jo(model):return True # delegated to separately pinned replacement array
    from types import SimpleNamespace
    from methods.novel.v3.calibrate import task
    reg=config();engine=calibration_engine(model)
    out=CAL/"permutation"/engine/model/("coverage_"+str(coverage))/generator
    final=out/f"chunk_{chunk:04d}.json"
    args=SimpleNamespace(stage="confirmation",model=model,coverage=coverage,generator=generator,scheme="permutation",engine=engine,
        chunk=chunk,seed=20261102,resamples=9999)
    names=["family_"+str(f)+"_feature_"+str(k) for f in (2*chunk,2*chunk+1) for k in range(13)]
    def valid():
        if not final.exists():return False
        data=json.loads(final.read_text())
        return data["gene_ids"]==names and len(data["rows"])==26 and data["provenance"]["source"]==reg["source"] and data["provenance"]["protocol"]==reg["protocol"]
    ok=retry(CAL/"attempts"/model/f"cov{coverage}_{generator}_{chunk:04d}.json",lambda:task(args),valid)
    return ok

def calibration_baseline(method,variant,generator,coverage,chunk):
    from methods.novel.v3.sim_inputs import freeze
    reg=config();tag=method+"_"+variant;out=CAL/"baselines"/tag/("coverage_"+str(coverage))/generator;out.mkdir(parents=True,exist_ok=True)
    final=out/f"chunk_{chunk:04d}.json"
    prov=dict(source=reg["source"],protocol=reg["protocol"],method=method,variant=variant,generator=generator,coverage=coverage,chunk=chunk,seed=20261102)
    names=["family_"+str(f)+"_feature_"+str(k) for f in (2*chunk,2*chunk+1) for k in range(13)]
    def valid():return saved_chunk(final,prov,names) is not None
    def work():
        frozen=freeze(CAL,coverage,generator,chunk,20261102,reg["source"]);rows=[]
        for family in (2*chunk,2*chunk+1):
            src=frozen/("family_"+str(family));raw=out/"native"/("family_"+str(family))
            r=native_variant(method,variant,src,raw,0)
            truth=pd.read_csv(src/"truth.tsv",sep="\t").set_index("gene_id")
            for row in r:
                row.update(truth_effect=float(truth.loc[row["gene_id"],"truth_effect"]),family=family,generator=generator,coverage=coverage)
                rows.append(row)
        if [r["gene_id"] for r in rows]!=names:raise ValueError("Native simulation families differ")
        atomic(final,dict(provenance=prov,gene_ids=names,rows=rows))
    return retry(CAL/"attempts"/tag/f"cov{coverage}_{generator}_{chunk:04d}.json",work,valid)

def cal_subtask(args):
    model,generator,coverage,chunk,method,variant=args
    # Separate subprocess prevents R/TF environment conflicts and bounds worker memory.
    cmd=[sys.executable,"-B",str(Path(__file__).resolve()),"cal-unit","--coverage",str(coverage),"--generator",generator,"--chunk",str(chunk)]
    cmd+=["--model",model] if model else ["--method",method,"--variant",variant]
    logs=ROOT/"logs/v3/calibration";logs.mkdir(parents=True,exist_ok=True)
    label=model or method+"_"+variant;path=logs/f"{label}_cov{coverage}_{generator}_{chunk:04d}.txt"
    with path.open("a") as f:result=subprocess.run(cmd,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
    return dict(label=label,generator=generator,coverage=coverage,chunk=chunk,ok=result.returncode==0,log=str(path.relative_to(ROOT)))

def stage_task(stage):
    reg=config();idx=int(os.environ.get("SLURM_ARRAY_TASK_ID","0"));bad=[]
    if stage=="prepare":prepare_views();return
    if stage=="calibration":
        coverage=(3,10,30)[idx//100];chunk=idx%100
        tasks=[(m,g,coverage,chunk,None,None) for g in GENERATORS for m in MODELS]
        tasks += [(None,g,coverage,chunk,m,v) for g in GENERATORS for m,v in VARIANTS]
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            for result in pool.map(cal_subtask,tasks):
                if not result["ok"]:bad.append(result)
                print("CAL-UNIT",json.dumps(result),flush=True)
    elif stage=="real":
        model=MODELS[idx]
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            futures=[pool.submit(real_view,model,kind,"full",2) for kind in ("pseudotime","day0_day3")]
            for future in futures:bad.extend(future.result())
    elif stage=="baselines":
        method,variant=VARIANTS[idx];bad=baseline_view(method,variant,workers=4)
    elif stage=="sensitivity":
        cases=[]
        for view in VIEWS:
            cases += [("pseudotime",view,m,None) for m in MODELS]
            cases += [("pseudotime",view,m,v) for m,v in VARIANTS]
        for view in VIEWS:cases += [("day0_day3",view,m,None) for m in MODELS]
        kind,view,method,variant=cases[idx]
        bad=real_view(method,kind,view,4) if variant is None else baseline_view(method,variant,kind,view,workers=1)
    elif stage=="gate":automatic_gate();return
    elif stage=="summary":summary_job();return
    if bad:raise RuntimeError(f"Stage {stage} task{idx}: exhausted chunks {bad}")

def chunk_counts():
    counts={}
    def count(label,folder,expected):
        done=len(list(Path(folder).glob("chunk_*.json")));counts[label]=dict(done=done,total=expected)
    for model in MODELS:
        engine=calibration_engine(model)
        count("calibration/"+model,CAL/"permutation"/engine/model,0) # recursive count below
        counts["calibration/"+model]=dict(done=len(list((CAL/"permutation"/engine/model).glob("coverage_*/*/chunk_*.json"))),total=5400)
        for kind in ("pseudotime","day0_day3"):
            count("real/"+kind+"/"+model,result_root(kind)/"models"/model,109)
        for kind in ("pseudotime","day0_day3"):
            done=sum(len(list((result_root(kind,v)/"models"/model).glob("chunk_*.json"))) for v in VIEWS)
            counts["sensitivity/"+kind+"/"+model]=dict(done=done,total=436)
    for method,variant in VARIANTS:
        tag=method+"_"+variant
        counts["calibration_baselines/"+tag]=dict(done=len(list((CAL/"baselines"/tag).glob("coverage_*/*/chunk_*.json"))),total=5400)
        count("baselines/pseudotime/"+tag,PRIMARY/"baselines"/tag,109)
        counts["baseline_sensitivity/pseudotime/"+tag]=dict(done=sum(len(list((result_root("pseudotime",v)/"baselines"/tag).glob("chunk_*.json"))) for v in VIEWS),total=436)
    return counts

def status():
    counts=chunk_counts();aggregate={}
    for name,rec in counts.items():
        stage=name.split("/")[0];x=aggregate.setdefault(stage,[0,0]);x[0]+=rec["done"];x[1]+=rec["total"]
    print("V3 STAGE                           CHUNKS DONE / TOTAL")
    for stage,(done,total) in aggregate.items():print(f"{stage:34s} {done:8d} / {total}")
    prepared=sum((dataset("pseudotime",v)/"manifest.json").exists() for v in VIEWS);print(f"{'pseudotime sensitivity inputs':34s} {prepared:8d} / 4")
    gate=json.loads((CAL/"gate.json").read_text()) if (CAL/"gate.json").exists() else {}
    print("\nMODEL  CALIBRATION  PRIMARY  SECONDARY  PSEUDO-SENS  DAY-SENS  GATE")
    for model in MODELS:
        nums=[counts["calibration/"+model],counts["real/pseudotime/"+model],counts["real/day0_day3/"+model],counts["sensitivity/pseudotime/"+model],counts["sensitivity/day0_day3/"+model]]
        text=" ".join(f"{r['done']}/{r['total']}" for r in nums)
        print(f"{model:5s} {text} {gate.get('models',{}).get(model,'pending')}")
    if fast_jo("J"):print("J/O revision:",json.loads((ROOT/"logs/v3/jo_fast.json").read_text())["revision"],"; analytic candidates, separately pinned source; gates unchanged.")
    print("\nDay0/day3 baseline sensitivities: READ-ONLY REUSE from protected chain1533193; no baseline rerun tasks.")
    if REG.exists():print("Jobs:",json.dumps(readreg().get("jobs",{}),sort_keys=True))
    return counts

def automatic_gate():
    from methods.novel.v3.calibrate import summarize,bh,wilson
    config()
    if fast_jo("J"):
        from cluster.v3_jo_runner import validate_gate_inputs
        validate_gate_inputs()
    summarize("confirmation")
    path=CAL/"gate.json";gate=json.loads(path.read_text());baseline={}
    for method,variant in VARIANTS:
        tag=method+"_"+variant;rows=[r for f in (CAL/"baselines"/tag).glob("coverage_*/*/chunk_*.json") for r in json.loads(f.read_text())["rows"]]
        baseline[tag]=dict(attempted=len(rows),valid=sum(r.get("pvalue") is not None for r in rows),expected=140400)
    if fast_jo("J"):
        from cluster.v3_jo_runner import amend_gate
        gate=amend_gate(gate)
    gate["baseline_completeness"]=baseline
    # Power paired by exact generator/coverage/family/feature IDs; never treat real genes as truth.
    powers={}
    for model in MODELS:
        route=gate.get("selected_routes",{}).get(model,{}).get("route")
        if not route:continue
        scheme,engine,_=route.split("/")
        model_folder=CAL/scheme/engine/model;deltas=[];family_groups=[]
        for coverage in (3,10,30):
          for generator in GENERATORS:
            if generator in ("variance_only","capture_confounded"):continue
            mf=model_folder/("coverage_"+str(coverage))/generator
            mr=[r for f in mf.glob("chunk_*.json") for r in json.loads(f.read_text())["rows"]]
            br={}
            for method,variant in VARIANTS:
                tag=method+"_"+variant
                rr=[r for f in (CAL/"baselines"/tag/("coverage_"+str(coverage))/generator).glob("chunk_*.json") for r in json.loads(f.read_text())["rows"]]
                br[tag]={r["gene_id"]:r for r in rr}
            for family in sorted(set(r["family"] for r in mr)):
                rr=[r for r in mr if r["family"]==family]
                if len(rr)!=13 or any(any(r["gene_id"] not in bb for r in rr) for bb in br.values()):continue
                truth=np.array([r["truth_effect"]>0 for r in rr])
                if not truth.any():continue
                def power(rows):
                    pp=[r["pvalue"] if r.get("pvalue") is not None else 1. for r in rows]
                    return float(np.mean(bh(pp)[truth]))
                vals=[power(rr)]+[power([bb[r["gene_id"]] for r in rr]) for bb in br.values()]
                deltas.append(vals);family_groups.append((coverage,generator,family))
        if deltas:
            x=np.array(deltas);observed=x.mean(axis=0);gain=observed[0]-max(observed[1:])
            rng=np.random.default_rng(20261102);draws=[]
            for _ in range(2000):
                v=x[rng.integers(0,len(x),len(x))].mean(axis=0);draws.append(v[0]-max(v[1:]))
            lower=float(np.quantile(draws,.025/12));upper=float(np.quantile(draws,1-.025/12))
            powers[model]=dict(families=len(x),power=float(observed[0]),best_baseline_power=float(max(observed[1:])),gain=float(gain),
                simultaneous_paired_ci=[lower,upper],superiority=bool(gain>=.05 and lower>0 and len(x)==9600 and all(b["attempted"]==b["expected"] for b in baseline.values())),
                note="Bonferroni simultaneous family-bootstrap interval across12 models; missing/invalid baseline outputs prevent a definitive claim")
    gate["power_comparison"]=powers;gate["automatic_complete"]=True;atomic(path,gate)
    logstep("Automatic v3 interpretation gate","- **Did:** Evaluated model null/FDR gates and exact-family native baseline power comparisons.\n- **Why:** Calibration gates interpretation only; real computation already runs concurrently.\n- **Model/biology/statistics:** Hard Wilson/FDR/power thresholds unchanged; failures/missing chunks remain explicit; paired max-baseline comparison with simultaneous intervals.\n- **Result:** "+json.dumps(gate.get("models",{}))+"\n- **Next:** Final report waits afterany and checks protected chain completeness.")

def scheduler_snapshot():
    text=subprocess.check_output(["squeue","-u","adrianc","-h","-o","%i|%T|%R"],text=True)
    queue={}
    for line in text.splitlines():
        parts=line.split("|",2)
        if len(parts)==3:queue.setdefault(parts[0].split("_")[0],[]).append(dict(id=parts[0],state=parts[1],reason=parts[2]))
    snap={}
    for job in PROTECTED:
        q=queue.get(str(job),[])
        account=subprocess.run(["sacct","-j",str(job),"-X","-nP","--format=JobIDRaw,State,ExitCode"],text=True,capture_output=True)
        states=[line.split("|")[1].split()[0] for line in account.stdout.splitlines() if "|" in line]
        control=subprocess.run(["scontrol","show","job",str(job),"-o"],text=True,capture_output=True).stdout
        deps=re.search(r"Dependency=(\S+)",control);depids=re.findall(r"(1533\d+)",deps.group(1)) if deps else []
        snap[str(job)]=dict(queue=q,states=states,dependencies=depids,control=control,
            failed=any(any(s.startswith(x) for x in ("FAILED","CANCELLED","TIMEOUT","OUT_OF_MEMORY","NODE_FAIL")) for s in states))
    return snap,queue

def protected_frontier(snap):
    def blocked(job,seen=None):
        seen=set() if seen is None else seen
        if job in seen:return False
        seen.add(job);rec=snap.get(job,{})
        if any("DependencyNeverSatisfied" in q["reason"] for q in rec.get("queue",[])):return True
        return any(snap.get(d,{}).get("failed") or blocked(d,seen.copy()) for d in rec.get("dependencies",[]))
    viable={j for j,r in snap.items() if r["queue"] and not blocked(j)}
    # Wait on the earliest viable unfinished ancestors; avoid blocked descendants forever.
    roots=[j for j in viable if not any(d in viable for d in snap[j].get("dependencies",[]))]
    return roots,[j for j in snap if blocked(j)]

def submit_job(stage,array=None,dependency=None,round_id=None):
    reg=readreg()
    limits={"prepare":(1,"8G"),"calibration":(4,"16G"),"real":(4,"16G"),"baselines":(4,"32G"),"sensitivity":(4,"16G"),"gate":(1,"4G"),"summary":(1,"4G")}
    cpu,mem=limits[stage]
    cmd=["sbatch","--parsable","--job-name=v3-"+stage,"--cpus-per-task="+str(cpu),"--mem="+mem]
    if array:cmd+=["--array="+array]
    if dependency:cmd+=["--dependency="+dependency]
    cmd+=["cluster/v3_pipeline.slurm",stage]
    job=subprocess.check_output(cmd,cwd=ROOT,text=True).strip().split(";")[0]
    with locked(ROOT/"logs/v3/registry.lock",blocking=True):
        reg=readreg();reg.setdefault("all_jobs",[]).append(dict(stage=stage,job=job,array=array,dependency=dependency,cpus=cpu,mem=mem))
        reg.setdefault("jobs",{})[stage]=job;atomic(REG,reg)
    return job

def summary_job():
    reg=config();snap,queue=scheduler_snapshot();frontier,blocked=protected_frontier(snap)
    current=os.environ.get("SLURM_JOB_ID","")
    active=[str(j["job"]) for j in reg.get("all_jobs",[]) if str(j["job"])!=current and str(j["job"]) in queue]
    if not active:
        active.extend(repair_missing())
    if frontier or active:
        waits=sorted(set(frontier+active))
        # afterany re-arms only on runnable frontiers, not impossible afterok descendants.
        job=submit_job("summary",dependency="afterany:"+":".join(waits))
        logstep("Summary waits on viable unfinished work","- **Did:** Rearmed summary"+job+" with afterany:"+":".join(waits)+".\n- **Why:** Wait for protected/new work while tolerating failed dependencies.\n- **Model/biology/statistics:** Blocked protected descendants are unavailable, never cancelled/resubmitted.\n- **Result:** Blocked protected IDs:"+str(blocked)+".\n- **Next:** Recheck completeness when viable work finishes.")
        return
    write_summary(snap,blocked)

def repair_missing():
    """Scheduler-loss repairs are bounded as well as each chunk's three attempts."""
    reg=readreg();rounds=reg.setdefault("repair_rounds",{});todo={}
    for i,model in enumerate(MODELS):
        if any(len(list((result_root(k)/"models"/model).glob("chunk_*.json")))<109 for k in ("pseudotime","day0_day3")):todo.setdefault("real",[]).append(i)
    for i,(method,variant) in enumerate(VARIANTS):
        if len(list((PRIMARY/"baselines"/(method+"_"+variant)).glob("chunk_*.json")))<109:todo.setdefault("baselines",[]).append(i)
    cases=[]
    for view in VIEWS:
        cases += [("pseudotime",view,m,None) for m in MODELS]+[("pseudotime",view,m,v) for m,v in VARIANTS]
    for view in VIEWS:cases += [("day0_day3",view,m,None) for m in MODELS]
    for i,(kind,view,method,variant) in enumerate(cases):
        folder=result_root(kind,view)/(Path("models")/method if variant is None else Path("baselines")/(method+"_"+variant))
        if len(list(folder.glob("chunk_*.json")))<109:todo.setdefault("sensitivity",[]).append(i)
    if any(not (dataset("pseudotime",v)/"manifest.json").exists() for v in VIEWS):todo["prepare"]=[0]
    for coverage_i,coverage in enumerate((3,10,30)):
      for chunk in range(100):
        missing=False
        for generator in GENERATORS:
            for model in MODELS:
                if fast_jo(model):continue # own bounded fast calibration repair
                engine=calibration_engine(model)
                if not (CAL/"permutation"/engine/model/("coverage_"+str(coverage))/generator/f"chunk_{chunk:04d}.json").exists():missing=True;break
            if missing:break
            for method,variant in VARIANTS:
                if not (CAL/"baselines"/(method+"_"+variant)/("coverage_"+str(coverage))/generator/f"chunk_{chunk:04d}.json").exists():missing=True;break
            if missing:break
        if missing:todo.setdefault("calibration",[]).append(coverage_i*100+chunk)
    submitted=[];prep=None
    for stage in ("prepare","calibration","real","baselines","sensitivity"):
        if stage not in todo or rounds.get(stage,0)>=2:continue
        rounds[stage]=rounds.get(stage,0)+1
        with locked(ROOT/"logs/v3/registry.lock",blocking=True):
            current=readreg();current["repair_rounds"]=rounds;atomic(REG,current)
        throttle={"calibration":10,"real":12,"baselines":7,"sensitivity":5}.get(stage)
        arr=(",".join(map(str,todo[stage]))+"%"+str(throttle)) if throttle else None
        dep="afterany:"+prep if stage=="sensitivity" and prep else None
        job=submit_job(stage,arr,dep);submitted.append(job)
        if stage=="prepare":prep=job
    if fast_jo("J"):
        from cluster.v3_jo_runner import repair_missing as fast_repair
        submitted.extend(fast_repair())
    needgate=not (CAL/"gate.json").exists() or not json.loads((CAL/"gate.json").read_text()).get("automatic_complete",False)
    if needgate and not submitted and rounds.get("gate",0)<2:
        rounds["gate"]=rounds.get("gate",0)+1
        with locked(ROOT/"logs/v3/registry.lock",blocking=True):
            current=readreg();current["repair_rounds"]=rounds;atomic(REG,current)
        submitted.append(submit_job("gate"))
    if submitted:
        gate=submit_job("gate",dependency="afterany:"+":".join(submitted));submitted.append(gate)
        logstep("Automatic bounded stage repair","- **Did:** Resubmitted only incomplete new v3 stage/task IDs; each stage has at most2 scheduler repairs, each chunk at most3 recorded attempts.\n- **Why:** Recover interrupted/missing chunks without repeating completed outcomes or touching protected jobs.\n- **Model/biology/statistics:** Invalid statistical fits are retained outcomes, not rerun until significant. Interpretation waits on refreshed gate.\n- **Result:** Repair jobs:"+",".join(submitted)+".\n- **Next:** afterany summary/completeness check.")
    return submitted

def write_summary(protected,blocked):
    counts=chunk_counts();missing={k:v for k,v in counts.items() if v["done"]!=v["total"]}
    gate=json.loads((CAL/"gate.json").read_text()) if (CAL/"gate.json").exists() else dict(models={m:"pending" for m in MODELS})
    out=PRIMARY/"summary";out.mkdir(parents=True,exist_ok=True);tables=[];complete_records=[]
    for model in MODELS:
      for kind in ("pseudotime","day0_day3"):
        rows=[r for f in (result_root(kind)/"models"/model).glob("chunk_*.json") for r in json.loads(f.read_text())["rows"]]
        valid=[r for r in rows if r.get("pvalue") is not None];passed=gate.get("automatic_complete",False) and gate.get("models",{}).get(model)=="pass"
        if rows:
            df=pd.DataFrame([dict(gene_id=r["gene_id"],pvalue=r.get("pvalue"),effect=r.get("effect"),status=r.get("status")) for r in rows])
            route=gate.get("selected_routes",{}).get(model,{}).get("route")
            engine=route.split("/")[1] if route else None;scheme=route.split("/")[0] if route else None
            masks=[]
            for r in rows:
                d=r.get("diagnostics",{})
                calibrated=passed and ((engine=="analytic" and d.get("route")=="analytic_candidate") or (engine=="sequential" and d.get("route")=="Besag-Clifford" and d.get("resampling")==scheme))
                masks.append(bool(calibrated and r.get("pvalue") is not None))
            df["interpretation"]=["calibration_pass" if ok else "unvalidated_do_not_call_discoveries" for ok in masks]
            from scipy.stats import false_discovery_control
            pp=df.pvalue.fillna(1.).to_numpy(float);df["qvalue_candidate"]=false_discovery_control(pp,method="bh")
            df["qvalue_validated"]=false_discovery_control(np.where(masks,pp,1.),method="bh")
            df["discovery"]=np.asarray(masks)&(df.qvalue_validated<=.05)
            df.to_csv(out/(kind+"_"+model+".csv"),index=False)
            tables.append(dict(model=model,benchmark=kind,attempted=len(rows),valid=len(valid),gate=gate.get("models",{}).get(model,"pending"),
                discoveries=int(df.discovery.sum()) if passed else None))
    # Protected sensitivities are read only, with expected source-eligible genes checked.
    reuse=[]
    for view in VIEWS:
        base=ROOT/"benchmarks/results/cuomo_sensitivity"/view
        source=ROOT/"data/processed/cuomo/sensitivity"/view/"genes.tsv"
        expected=set(pd.read_csv(source,sep="\t").gene_id) if source.exists() else set()
        for method in ("scdali","airpart","daesc_bb","daesc_mix"):
            path=base/(method+(".jsonl" if method=="scdali" else ".csv"))
            if not path.exists():reuse.append(dict(view=view,method=method,status="missing",expected=len(expected),path=str(path.relative_to(ROOT))));continue
            rr=[json.loads(s) for s in path.read_text().splitlines()] if method=="scdali" else pd.read_csv(path).to_dict("records")
            ids=[r["gene_id"] for r in rr];ok=len(ids)==len(set(ids)) and set(ids)==expected
            reuse.append(dict(view=view,method=method,status="complete" if ok else "incomplete_or_foreign_ids",rows=len(rr),expected=len(expected),path=str(path.relative_to(ROOT))))
    unavailable_path=ROOT/"logs/v3/protected_unavailable.json"
    unavailable=json.loads(unavailable_path.read_text()) if unavailable_path.exists() else {}
    complete=not missing and all(x["status"]=="complete" for x in reuse) and not blocked and not any(r.get("failed") for r in protected.values())
    atomic(out/"completeness.json",dict(complete=complete,stages=counts,missing=missing,protected=protected,blocked=blocked,reused_sensitivities=reuse,gate=gate,unavailable_protected_comparisons=unavailable))
    pd.DataFrame(tables).to_csv(out/"model_comparison.csv",index=False)
    lines=["# v3 Cuomo execution report","",f"Generated {datetime.datetime.now().isoformat()}. Complete: {complete}.","",
        "Calibration gates interpretation only. All raw computation ran concurrently. Failed/incomplete models have no validated discoveries.",
        "", "## Model results","",pd.DataFrame(tables).to_csv(index=False),"",
        "## Completeness","",json.dumps(missing,indent=2),"",
        "Protected baseline day0/day3 sensitivity results were read-only reused; missing files/failed tasks remain explicit.",
        "Blocked protected dependencies: "+str(blocked)+".",
        "Unavailable protected comparisons: "+json.dumps(unavailable.get("comparisons",{})),
        "","Statistical limitations: one Cuomo study; pseudotime observational; F strict donor replication is transductive/unavailable without independent segment weights; B penetrance/D lfdr secondary estimates unavailable. Real gene enrichment is not power truth."]
    report="\n".join(lines)+"\n";(out/"REPORT_v3.md").write_text(report)
    (ROOT/"REPORT.md").write_text(report)
    # Runtime/diagnostic figures from actual recorded outcomes, no unsupported superiority plots.
    if tables:
        import matplotlib;matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(10,4))
        primary=[x for x in tables if x["benchmark"]=="pseudotime"]
        ax.bar([x["model"] for x in primary],[x["valid"] for x in primary]);ax.set_ylabel("Genes with numerical p-values");ax.set_xlabel("Model")
        ax.set_title("Cuomo v3 outcomes — calibration status in accompanying table")
        fig.tight_layout();figdir=ROOT/"figures/v3";figdir.mkdir(parents=True,exist_ok=True)
        fig.savefig(figdir/"fig_fit_completeness_v3.png",dpi=300);fig.savefig(figdir/"fig_fit_completeness_v3.pdf");plt.close(fig)
    logstep("Final v3 summary emitted","- **Did:** Wrote REPORT.md, model/completeness tables and a completeness figure after viable new/protected work ended.\n- **Why:** Report even when protected or new tasks fail.\n- **Model/biology/statistics:** Unvalidated raw p-values remain explicitly unvalidated; hard gates unchanged; no winner fabricated from discovery counts. Protected sensitivity outputs are reused with gene-ID completeness checks.\n- **Result:** Complete="+str(complete)+", missing stage keys="+str(len(missing))+", blocked protected="+str(blocked)+".\n- **Next:** Review report failures/limitations and validated paired power evidence.")

def submit_pipeline():
    os.chdir(ROOT)
    if not str(ROOT).startswith("/home/adrianc/sc2_project_20261030_full"):raise RuntimeError("Remote active project required")
    if REG.exists():raise RuntimeError("Pipeline already submitted; inspect registry")
    old=subprocess.run(["squeue","-j","1533239","-h"],text=True,capture_output=True)
    if old.stdout.strip():raise RuntimeError("Initial v3 array still stopping; do not overlap CPU budgets")
    previous=CAL
    if previous.exists():
        archive=CAL.with_name("confirmation_initial_1533239")
        if archive.exists():raise RuntimeError("Initial archive exists; inspect")
        previous.rename(archive);CAL.mkdir(parents=True)
        # Retain old source/protocol panels in the archive; fresh pinned training avoids provenance mixing.
    value=dict(created=time.time(),source=source_hash(),protocol=digest(ROOT/"benchmarks/PROTOCOL_v3.md"),
        jobs={},all_jobs=[],retry_limit=2,max_new_cpus=140,interpretation_gate_only=True,
        resource_budget=dict(calibration=40,real=48,baselines=28,sensitivity=20,gate=1,summary=1,prepare=1),
        native_hashes={p:digest(ROOT/p) for p in ("methods/novel/v3/baseline_native.R","methods/novel/v3/baseline_scdali.py","cluster/v3_export_native.R")})
    atomic(REG,value)
    prep=submit_job("prepare")
    cal=submit_job("calibration","0-299%10")
    real=submit_job("real","0-11%12")
    base=submit_job("baselines","0-6%7")
    sens=submit_job("sensitivity","0-123%5","afterany:"+prep)
    gate=submit_job("gate",dependency="afterany:"+cal)
    summary=submit_job("summary",dependency="afterany:"+":".join([prep,cal,real,base,sens,gate,"1533190"]))
    graph=[f"{prep} prepare --afterany--> {sens} pseudotime+secondary sensitivities",
        f"{cal} calibration (new12 + native7, exact families) --afterany--> {gate} automatic interpretation gate",
        f"{real} real12: primary pseudotime + secondary day0/day3 [NO calibration dependency]",
        f"{base} pseudotime native baselines [NO calibration dependency]",
        f"{prep},{cal},{real},{base},{sens},{gate},1533190 --afterany--> {summary} final-summary frontier/completeness watcher",
        "Protected:1533190 ->1533191 ->1533192[%4] ->1533193[%4] ->1533194; unchanged afterok dependencies",
        "Final watcher re-arms afterany on viable protected frontiers; failed-dependency descendants become missing, not permanent blockers.",
        "New CPU maximum across all simultaneous stages:40+48+28+20+1+1+1=139 <=140. Sensitivity waits for prepare; gate waits for calibration."]
    (ROOT/"logs/v3/dependencies.txt").write_text("\n".join(graph)+"\n")
    logstep("Complete v3 pipeline submitted concurrently","- **Did:** Submitted real12 primary+secondary and pseudotime baselines NOW in parallel with matched-family calibration; prepared donor/read sensitivities; submitted automatic gate and afterany final-summary watcher. Superseded only initial v3 array1533239, retained its outputs/training archive. Protected jobs untouched except authorized%4 updates.\n- **Why:** User directs calibration to gate interpretation, not computation, and requests unattended completion.\n- **Model/biology/statistics:** New12 and native7 variants share exact simulated families. Chunk attempts are persisted and bounded at3(total2retries); invalid fits retained scientifically, not retried until favorable. Native protected secondary sensitivities read-only reused. Summary tolerates failed protected dependencies.\n- **Result:** "+json.dumps(readreg()["jobs"])+". Aggregate newCPU bound139<=140, main arrays136CPU; queued tasks446 plus protected35 <500.\n- **Next:** Concurrent computation; automatic gate, bounded recovery and completeness-marked final report.")
    print(json.dumps(readreg()["jobs"],indent=2))
    print("\n".join(graph))

def main():
    parser=argparse.ArgumentParser();parser.add_argument("command",choices=["submit","task","status","cal-unit"])
    parser.add_argument("stage",nargs="?");parser.add_argument("--model");parser.add_argument("--method");parser.add_argument("--variant")
    parser.add_argument("--coverage",type=int);parser.add_argument("--generator");parser.add_argument("--chunk",type=int)
    args=parser.parse_args()
    if args.command=="submit":submit_pipeline()
    elif args.command=="status":status()
    elif args.command=="task" and args.stage=="summary":
        # Reporting is independent of the gate; no fit repair or figure path.
        os.execv(sys.executable,[sys.executable,"-B",str(ROOT/"cluster/v3_publication_summary.py"),"--root",str(ROOT)])
    elif args.command=="task":stage_task(args.stage)
    else:
        ok=calibration_model(args.model,args.generator,args.coverage,args.chunk) if args.model else calibration_baseline(args.method,args.variant,args.generator,args.coverage,args.chunk)
        raise SystemExit(0 if ok else 1)
if __name__=="__main__":main()
