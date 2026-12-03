"""Give reliability spare resources without reducing any model/calibration allocation."""
import argparse,collections,datetime,fcntl,json,math,os,re,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
CPU_LIMIT=140;MEM_LIMIT=690*1024;RESERVE_CPU=4;RESERVE_MEM=16*1024
STATE=ROOT/'logs/v3/resource_budget.json'
RELIABILITY=('v3-sensitivity','v3-jo-sensitivity')

def atomic(path,value):
    path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(path)

def memory_mb(value):
    m=re.match(r'([0-9.]+)([KMGT]?)',str(value));number=float(m[1]);unit=m[2]
    return number*{'':1,'K':1/1024,'M':1,'G':1024,'T':1024**2}[unit]

def census():
    text=subprocess.check_output(['squeue','-r','-u','adrianc','-h','-o','%i|%T|%C|%m|%D|%j|%R|%l|%P'],text=True)
    grouped=collections.defaultdict(list)
    for line in text.splitlines():
        row=line.split('|');grouped[row[0].split('_')[0]].append(row)
    result=[]
    for job,rows in grouped.items():
        array=any('_' in r[0] for r in rows)
        control=subprocess.run(['scontrol','show','job',job,'-o'],text=True,capture_output=True).stdout
        # All array elements share the throttle; do not print the full multi-element output.
        fields=dict(re.findall(r'(\w+)=(\S+)',control));throttle=int(fields.get('ArrayTaskThrottle','0'))
        mem=max(memory_mb(r[3])*int(r[4]) for r in rows)
        if fields.get('MinMemoryCPU'):mem=max(mem,memory_mb(fields['MinMemoryCPU'])*max(int(r[2]) for r in rows))
        tres=dict(part.split('=',1) for part in fields.get('TRES','').split(',') if '=' in part)
        if tres.get('mem'):mem=max(mem,memory_mb(tres['mem']))
        if mem==0:mem=MEM_LIMIT+1 # Unbounded memory is not spare capacity
        result.append(dict(job=job,name=rows[0][5],array=array,running=sum(r[1]!='PENDING' for r in rows),pending=sum(r[1]=='PENDING' for r in rows),
            cpus=max(int(r[2]) for r in rows),memory_mb=mem,throttle=throttle if throttle else len(rows),
            time_limits=sorted(set(r[7] for r in rows)),partitions=sorted(set(r[8] for r in rows)),running_ids=[r[0] for r in rows if r[1]!='PENDING'],
            dependencies=fields.get('Dependency')))
    return result

def units(g,throttle=None):
    if not g['array']:return g['running']+g['pending']
    return max(g['running'],min(g['running']+g['pending'],g['throttle'] if throttle is None else throttle))

def envelope(groups,overrides=None,exclude=None):
    overrides={} if overrides is None else overrides
    arrays=[g for g in groups if g['array'] and g['job']!=exclude];other=[g for g in groups if not g['array'] and g['job']!=exclude]
    cpu=max(RESERVE_CPU,sum(units(g)*g['cpus'] for g in other));mem=max(RESERVE_MEM,sum(units(g)*g['memory_mb'] for g in other))
    for g in arrays:
        n=units(g,overrides.get(g['job']));cpu+=n*g['cpus'];mem+=n*g['memory_mb']
    return dict(cpus=cpu,memory_mb=mem,memory_gb=round(mem/1024,3))

def spare_cap(groups,target):
    other=envelope(groups,exclude=target['job'])
    free=min(math.floor((CPU_LIMIT-other['cpus'])/target['cpus']),math.floor((MEM_LIMIT-other['memory_mb'])/target['memory_mb']))
    return min(target['running']+target['pending'],free)

def log(title,body):
    with (ROOT/'logs/v3/progress.lock').open('a+') as f:
        fcntl.flock(f,fcntl.LOCK_EX)
        with (ROOT/'PROGRESS.md').open('a') as out:
            out.write('\n## ['+datetime.datetime.now().isoformat(timespec='minutes')+'] '+title+'\n'+body+'\n')
    print(title,body,flush=True)

def rebalance():
    groups=census();changes=[]
    # Original reliability gets spare slots first. Other analyses' throttles are never changed.
    targets=sorted([g for g in groups if g['array'] and g['name'] in RELIABILITY and g['pending']],key=lambda g:(g['name']!='v3-sensitivity',int(g['job'])))
    for initial in targets:
        groups=census();target=next((g for g in groups if g['job']==initial['job']),None)
        if target is None:continue
        cap=spare_cap(groups,target)
        if cap<1:
            # Never change running allocations or use throttle zero (which means unlimited).
            continue
        proposed=envelope(groups,{target['job']:cap})
        if proposed['cpus']>CPU_LIMIT or proposed['memory_mb']>MEM_LIMIT:continue
        if cap!=target['throttle']:
            subprocess.run(['scontrol','update','JobId='+target['job'],'ArrayTaskThrottle='+str(cap)],check=True)
            change=dict(job=target['job'],old=target['throttle'],new=cap,running=target['running'],envelope=proposed);changes.append(change)
            log('Reliability receives verified spare capacity','- **Did:** scontrol update JobId='+target['job']+' ArrayTaskThrottle='+str(cap)+'.\n- **Why:** Use spare allocation without reducing any model/calibration concurrency.\n- **Model/biology/statistics:** Scheduling only; checkpoints, precision, source hashes and gate/report dependencies unchanged. Running tasks are counted even above a lowered throttle.\n- **Result:** '+json.dumps(change)+'. All-user budget<=140CPU/690G, including eligible pending arrays and4CPU/16G controller reserve.\n- **Next:** Verify actual starts in resource_budget.json and reassign later freed capacity.')
    groups=census();bound=envelope(groups)
    previous=json.loads(STATE.read_text()) if STATE.exists() else {}
    current={g['job']:g['running_ids'] for g in groups if g['name'] in RELIABILITY}
    started={j:sorted(set(ids)-set(previous.get('reliability_running_ids',{}).get(j,[]))) for j,ids in current.items()}
    newly_started={j:ids for j,ids in started.items() if ids}
    if newly_started and previous:
        print('VERIFIED_RELIABILITY_STARTS',json.dumps(newly_started),flush=True)
        with (ROOT/'logs/v3/resource_starts.jsonl').open('a') as f:f.write(json.dumps(dict(time=time.time(),started=newly_started))+'\n')
    running_cpu=sum(g['running']*g['cpus'] for g in groups);running_mem=sum(g['running']*g['memory_mb'] for g in groups)
    record=dict(time=time.time(),limits=dict(cpus=CPU_LIMIT,memory_gb=690),controller_reserve=dict(cpus=RESERVE_CPU,memory_gb=16),
        envelope=bound,running=dict(cpus=running_cpu,memory_gb=round(running_mem/1024,3)),jobs=groups,
        reliability_running_ids=current,changes=changes,policy='Preserve all non-reliability throttles; use only spare future capacity; priority original reliability, then J/O reliability',
        within_budget=bound['cpus']<=CPU_LIMIT and bound['memory_mb']<=MEM_LIMIT)
    atomic(STATE,record)
    if not record['within_budget']:print('EXISTING_ENVELOPE_EXCEEDS_BUDGET; no unsafe increase performed',json.dumps(bound),flush=True)
    print('RESOURCE_BUDGET',json.dumps({k:record[k] for k in ('running','envelope','within_budget')}),flush=True)
    return record

def main():
    p=argparse.ArgumentParser();p.add_argument('command',choices=['once','watch','status']);a=p.parse_args();os.chdir(ROOT)
    if a.command=='status':
        if not STATE.exists():print('Controller not initialized');return
        r=json.loads(STATE.read_text());print('All-user running:',r['running'],'Reserved future envelope:',r['envelope'],'Limits:',r['limits'])
        print('Policy: preserve all model/calibration throttles; reliability receives spare capacity only.')
        for g in r['jobs']:print(g['job'],g['name'],'running='+str(g['running']),'pending='+str(g['pending']),'throttle='+str(g['throttle']),'memory/task='+str(round(g['memory_mb']/1024,3))+'G')
        return
    if a.command=='once':rebalance();return
    began=time.time();log('Spare-capacity reliability controller started','- **Did:** Started '+os.getenv('SLURM_JOB_ID','')+' with1CPU/512M on defq610,6-23h limit.\n- **Why:** User clarification: preserve model and calibration progress; expand reliability only with spare capacity.\n- **Model/biology/statistics:** No statistical/input/output/dependency changes; all user jobs and pending array caps counted.\n- **Result:** Hard140CPU/690G ceiling with4CPU/16G controller reserve.\n- **Next:** Recheck every30s; exit after computational jobs finish, without becoming a final-summary dependency.')
    while True:
        try:
            r=rebalance()
            if not any((g['array'] and g['name'].startswith('v3-')) or g['name'] in ('v3-gate','v3-summary') for g in r['jobs']):break
            if time.time()-began>6*86400:
                job=subprocess.check_output(['sbatch','--parsable','--dependency=afterany:'+os.environ['SLURM_JOB_ID'],'cluster/v3_resources.slurm'],text=True).strip()
                log('Reliability controller renewed','- **Did:** Submitted afterany successor '+job+'.\n- **Why:** Continue resource supervision beyond one allocation.\n- **Model/biology/statistics:** Scheduler only.\n- **Result:** No overlap; both controllers fit reserved CPU/memory envelope.\n- **Next:** Successor resumes checks.');break
        except Exception as e:print('RESOURCE_CONTROLLER_ERROR',repr(e),flush=True)
        time.sleep(30)
    log('Reliability resource controller ended','- **Did:** Ended monitoring.\n- **Why:** Computational arrays complete or successor scheduled.\n- **Model/biology/statistics:** Gate and summary dependencies unchanged.\n- **Result:** Final budget snapshot retained.\n- **Next:** Existing automatic gate/final report.')
if __name__=='__main__':main()
