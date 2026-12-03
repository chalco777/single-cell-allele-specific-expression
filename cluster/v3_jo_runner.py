"""Isolated J/O fast confirmation and production orchestration."""
import argparse,concurrent.futures,csv,json,multiprocessing,os,shutil,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
from methods.novel.v3.jo_fast import fit,REVISION,revision_hash
from methods.novel.v3.persistence import atomic,digest,locked,saved_chunk
from methods.novel.v3.run import seed_for,source_hash
from methods.novel.v3.simulation import GENERATORS,generate
from methods.novel.v3.calibrate import family_artifact
import cluster.v3_pipeline as pipeline
REG=ROOT/'logs/v3/jo_fast.json'
SENS_CASES=[(kind,view,model) for kind in ('pseudotime','day0_day3') for view in pipeline.VIEWS for model in ('J','O')]

def config():
    r=json.loads(REG.read_text())
    if r['source']!=revision_hash() or r['base_source']!=source_hash() or r['protocol']!=digest(ROOT/'benchmarks/PROTOCOL_v3_JO_FAST.md'):raise RuntimeError('Fast J/O revision provenance changed')
    return r

def calibration_unit(payload):
    model,coverage,generator,chunk=payload;r=config();legacy=pipeline.config()
    dest=pipeline.CAL/'permutation'/'analytic'/model/('coverage_'+str(coverage))/generator
    names=['family_'+str(f)+'_feature_'+str(k) for f in (2*chunk,2*chunk+1) for k in range(13)]
    prov=dict(model=model,coverage=coverage,generator=generator,scheme='permutation',engine='analytic',stage='confirmation',chunk=chunk,
        seed=20261102,source=legacy['source'],protocol=legacy['protocol'],maximum=0,fast_revision=REVISION,fast_source=r['source'],fast_protocol=r['protocol'])
    final=dest/f'chunk_{chunk:04d}.json'
    def valid():return saved_chunk(final,prov,names) is not None
    def work():
        with locked(dest/f'chunk_{chunk:04d}.lock'):
            if valid():return
            rows=[]
            for family in (chunk*2,chunk*2+1):
                meta,artifact=family_artifact(pipeline.CAL,coverage,family,20261102,legacy['source'])
                for within,effect in enumerate([0.]*10+[.25,.5,.8]):
                    name=f'family_{family}_feature_{within}';path=dest/('row_'+name+'.json')
                    if path.exists():
                        old=json.loads(path.read_text())
                        if old['provenance']!=prov:raise ValueError('Changed fast calibration gene')
                        rows.append(old['row']);continue
                    truth=0. if generator in ('variance_only','capture_confounded') else effect
                    d=generate(generator,coverage,truth,seed_for(20261102,generator,coverage,family,within),meta,name)
                    row=fit(d,model,artifact);row.update(truth_effect=truth,family=family,generator=generator,coverage=coverage)
                    atomic(path,dict(provenance=prov,row=row));rows.append(row)
            atomic(final,dict(provenance=prov,gene_ids=names,rows=rows))
    ok=pipeline.retry(pipeline.CAL/'attempts'/('fast_'+model)/f'cov{coverage}_{generator}_{chunk:04d}.json',work,valid)
    print('FAST-CAL',model,coverage,generator,chunk,ok,flush=True)
    return ok

def calibration_pack(index):
    model=('J','O')[index//50];tasks=[]
    for i in range((index%50)*6,(index%50)*6+6):
        coverage=(3,10,30)[i//100];chunk=i%100
        tasks.extend((model,coverage,g,chunk) for g in GENERATORS)
    with concurrent.futures.ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('spawn')) as pool:
        return all(list(pool.map(calibration_unit,tasks)))

def validate_gate_inputs():
    """Legacy source checks plus independent exact revision pin; prevents mixed outcomes."""
    r=config()
    for model in ('J','O'):
        for p in (pipeline.CAL/'permutation'/'analytic'/model).glob('coverage_*/*/chunk_*.json'):
            v=json.loads(p.read_text())['provenance']
            if v.get('fast_source')!=r['source'] or v.get('fast_protocol')!=r['protocol']:raise ValueError('Mixed fast calibration revisions: '+str(p))

def amend_gate(gate):
    validate_gate_inputs();r=config()
    for model in ('J','O'):
        route='permutation/analytic/'+model
        passed=gate.get('routes',{}).get(route)=='pass'
        gate['models'][model]='pass' if passed else 'untested_or_failed'
        gate['selected_routes'][model]=dict(status=gate['models'][model],route=route if passed else None,revision=REVISION)
    gate['fast_revision']=dict(name=REVISION,source=r['source'],protocol=r['protocol'])
    return gate

def submit(stage,array,dependency=None):
    r=config();cmd=['sbatch','--parsable','--job-name=v3-jo-'+stage,'--array='+array]
    if dependency:cmd+=['--dependency='+dependency]
    cmd+=['cluster/v3_jo_fast.slurm',stage]
    job=subprocess.check_output(cmd,cwd=ROOT,text=True).strip().split(';')[0]
    with locked(ROOT/'logs/v3/registry.lock',blocking=True):
        reg=pipeline.readreg();reg['all_jobs'].append(dict(stage='jo-'+stage,job=job,array=array,cpus=4,mem='16G',dependency=dependency))
        reg['jobs']['jo-'+stage]=job;reg['max_new_cpus_with_fast_jo']=138;atomic(pipeline.REG,reg)
    r=json.loads(REG.read_text());r.setdefault('jobs',{})[stage]=job;atomic(REG,r)
    return job

def repair_missing():
    r=config();rounds=r.get('calibration_repair_rounds',0)
    if rounds>=2:return []
    missing=[]
    for index in range(100):
        model=('J','O')[index//50];incomplete=False
        for i in range((index%50)*6,(index%50)*6+6):
            coverage=(3,10,30)[i//100];chunk=i%100
            if any(not (pipeline.CAL/'permutation'/'analytic'/model/('coverage_'+str(coverage))/g/f'chunk_{chunk:04d}.json').exists() for g in GENERATORS):incomplete=True;break
        if incomplete:missing.append(index)
    if not missing:return []
    r['calibration_repair_rounds']=rounds+1;atomic(REG,r)
    return [submit('calibration',','.join(map(str,missing))+'%12')]

def clean_results():
    """Explicit user-requested deletion restricted to result directories named J/O."""
    if str(ROOT)!='/home/adrianc/sc2_project_20261030_full':raise RuntimeError('Active remote project required')
    deleted=[]
    candidates=[]
    for base in (ROOT/'benchmarks/results/cuomo_pseudotime',ROOT/'benchmarks/results/cuomo_day0_day3_v3'):
        candidates.extend(base/sub/model for sub in ('models','smoke','smoke_analytic','smoke_full') for model in ('J','O'))
        candidates.extend(base/'sensitivity'/view/'models'/model for view in pipeline.VIEWS for model in ('J','O'))
    calbase=ROOT/'simulations/results/v3_calibration'
    for stage in calbase.iterdir():
        if not stage.is_dir():continue
        candidates.extend(stage/scheme/engine/model for scheme in ('permutation','parametric_fixed','parametric') for engine in ('analytic','sequential','auto','benchmark') for model in ('J','O'))
        candidates.extend(stage/'attempts'/model for model in ('J','O','fast_J','fast_O'))
    for p in candidates:
        if not p.exists():continue
        if any(token in p.parts for token in ('input','artifacts','baselines')):raise RuntimeError('Refusing shared/input deletion')
        files=sum(len(names) for _,_,names in os.walk(p));deleted.append(dict(path=str(p.relative_to(ROOT)),files=files))
        atomic(ROOT/'logs/v3/jo_fast_deletions.json',dict(revision=REVISION,deleted=deleted,time=time.time(),state='deleting'))
        shutil.rmtree(p)
    # Remove only J/O records from the old aggregate timing artifacts.
    for base in (ROOT/'benchmarks/results/cuomo_pseudotime/timing',ROOT/'benchmarks/results/cuomo_day0_day3_v3/timing'):
        for p in base.glob('smoke20.*'):
            if p.suffix=='.json':
                v=json.loads(p.read_text());v['models']=[x for x in v.get('models',[]) if x.get('model') not in ('J','O')];atomic(p,v)
            elif p.suffix=='.csv':
                with p.open() as f:reader=csv.DictReader(f);fields=reader.fieldnames;rows=[x for x in reader if x.get('model') not in ('J','O')]
                with p.open('w') as f:writer=csv.DictWriter(f,fields);writer.writeheader();writer.writerows(rows)
            elif p.suffix=='.md':
                p.write_text('\n'.join(line for line in p.read_text().splitlines() if not any(line.lstrip().startswith('| '+m+' ') for m in ('J','O')))+'\n')
    atomic(ROOT/'logs/v3/jo_fast_deletions.json',dict(revision=REVISION,deleted=deleted,time=time.time()))
    pipeline.logstep('Superseded J/O results deleted as explicitly requested','- **Did:** Deleted only old J/O real/sensitivity/calibration/development/smoke outcomes and attempts; removed their old aggregate timing records. Inventory: logs/v3/jo_fast_deletions.json.\n- **Why:** Replace impractical tests without mixing revisions.\n- **Model/biology/statistics:** Inputs, synthetic training, baseline results and the other ten model outcomes were preserved; old logs/specifications remain historical audit only.\n- **Result:** Deleted directories='+str(len(deleted))+', files='+str(sum(x['files'] for x in deleted))+'.\n- **Next:** Analytic J/O recomputation of both full benchmarks, all8 sensitivity views and exact-family confirmation.')
    print(json.dumps(deleted,indent=2))

def main():
    p=argparse.ArgumentParser();p.add_argument('stage',choices=['calibration','real','sensitivity','clean','submit','verify'])
    a=p.parse_args();os.chdir(ROOT)
    if a.stage=='clean':clean_results();return
    if a.stage=='verify':print(json.dumps(config(),indent=2));return
    if a.stage=='submit':
        if config().get('jobs'):raise RuntimeError('Replacement already submitted')
        jobs=dict(calibration=submit('calibration','0-99%12'),real=submit('real','0-1%2'),sensitivity=submit('sensitivity','0-15%2'))
        gate=pipeline.readreg()['jobs']['gate'];summary=pipeline.readreg()['jobs']['summary']
        subprocess.run(['scontrol','update','JobId='+gate,'Dependency=afterany:1533277:'+jobs['calibration']],check=True)
        waits=['1533277','1533278','1533280',gate,*jobs.values()]
        subprocess.run(['scontrol','update','JobId='+summary,'Dependency=afterany:'+':'.join(waits)],check=True)
        pipeline.logstep('Analytic J/O complete replacement pipeline submitted','- **Did:** Submitted '+json.dumps(jobs)+'; amended existing gate '+gate+' and summary '+summary+' afterany waits.\n- **Why:** Rerun all requested J/O analyses immediately without blocking other models or redoing baselines.\n- **Model/biology/statistics:** Exact same simulated families and hard gates; fast source/amendment pinned separately. Main25-gene and confirmation26-gene resumable chunks, max2 retries.\n- **Result:** Conservative CPU ceiling40 original calibration+12 remaining original real+20 original sensitivity+48 fast calibration+8 fast real+8 fast sensitivity+2 controllers=138<=140.100+2+16 new queued tasks fits QoS500. Protected chain already completed successfully.\n- **Next:** Production timings, calibration interpretation and final complete/missing report.')
        print(json.dumps(jobs,indent=2));return
    config();index=int(os.environ['SLURM_ARRAY_TASK_ID']);began=time.time()
    pipeline.logstep('Fast J/O task started','- **Did:** '+a.stage+' array index '+str(index)+', job '+os.getenv('SLURM_JOB_ID','')+'.\n- **Why:** User-authorized full replacement.\n- **Model/biology/statistics:** Registered analytic score revision; hard gates unchanged.\n- **Result:** Resumes validated checkpoints.\n- **Next:** Save chunks and task outcome.')
    if a.stage=='calibration':ok=calibration_pack(index)
    elif a.stage=='real':
        model=('J','O')[index]
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            rr=list(pool.map(lambda kind:pipeline.real_view(model,kind,'full',2),('pseudotime','day0_day3')))
        ok=not any(rr)
    else:
        kind,view,model=SENS_CASES[index];ok=not pipeline.real_view(model,kind,view,4)
    pipeline.logstep('Fast J/O task ended','- **Did:** '+a.stage+' index '+str(index)+' elapsed '+str(round((time.time()-began)/3600,3))+'h.\n- **Why:** Save resumable task outcome.\n- **Model/biology/statistics:** Invalid fits are retained outcomes, never retried until favorable.\n- **Result:** Chunk completion='+str(ok)+'.\n- **Next:** Automatic gate and afterany summary; bounded repairs for missing chunks.')
    if not ok:raise SystemExit(1)
if __name__=='__main__':main()
