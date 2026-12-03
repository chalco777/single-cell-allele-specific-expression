"""One explicit replacement transaction; invoke only after staging verified revision."""
import json,os,shlex,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from methods.novel.v3.jo_fast import REVISION,revision_hash
from methods.novel.v3.run import source_hash
from methods.novel.v3.persistence import atomic,digest
import cluster.v3_pipeline as pipeline
from cluster.v3_jo_runner import clean_results
os.chdir(ROOT)
assert str(ROOT)=='/home/adrianc/sc2_project_20261030_full'
assert source_hash()==pipeline.readreg()['source']
marker=ROOT/'logs/v3/jo_fast.json'
if marker.exists():raise RuntimeError('Transition already initiated; inspect rather than repeat deletion')
atomic(marker,dict(revision=REVISION,source=revision_hash(),base_source=source_hash(),protocol=digest(ROOT/'benchmarks/PROTOCOL_v3_JO_FAST.md'),created=time.time(),state='transition'))
old_sens={8,11,27,30,46,49,65,68,84,87,96,99,108,111,120,123}
def obsolete_ids():
    r=subprocess.run(['squeue','-r','-j','1533278,1533280','-h','-o','%i'],text=True,capture_output=True,check=True)
    ids=[]
    for line in r.stdout.splitlines():
        s=line.strip()
        if '_' not in s:continue
        base,index=s.split('_',1)
        if index.isdigit() and ((base=='1533278' and int(index) in (8,11)) or (base=='1533280' and int(index) in old_sens)):ids.append(s)
    return ids
ids=obsolete_ids()
if ids:subprocess.run(['scancel',*ids],check=True)
print('CANCELLED_OLD_JO_ONLY',ids,flush=True)
for _ in range(15):
    if not obsolete_ids():break
    time.sleep(2)
else:raise RuntimeError('Old J/O allocations have not drained; no deletion performed')
node_code=r"""import os,signal,json
matches=[]
for item in os.listdir('/proc'):
 if not item.isdigit():continue
 p='/proc/'+item
 try:
  if os.stat(p).st_uid!=os.getuid():continue
  args=open(p+'/cmdline','rb').read().decode().split(chr(0));args=[a for a in args if a]
  if 'cal-unit' not in args or '--model' not in args:continue
  if not any(a.endswith('/cluster/v3_pipeline.py') or a=='cluster/v3_pipeline.py' for a in args):continue
  if args[args.index('--model')+1] not in ('J','O'):continue
  env=open(p+'/environ','rb').read().decode(errors='replace').split(chr(0))
  if 'SLURM_ARRAY_JOB_ID=1533277' not in env:continue
  os.kill(int(item),signal.SIGTERM);matches.append(dict(pid=int(item),argv=args))
 except (FileNotFoundError,ProcessLookupError,PermissionError):pass
print(json.dumps(matches))
"""
killed={}
for node in ('droidnode009','droidnode010'):
    cmd='python3 -c '+shlex.quote(node_code)
    r=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=10',node,cmd],text=True,capture_output=True,check=True)
    killed[node]=json.loads(r.stdout)
    print('TERMINATED_OLD_JO_CALIBRATION',node,r.stdout.strip(),flush=True)
atomic(ROOT/'logs/v3/jo_fast_transition.json',dict(cancelled=ids,killed_calibration=killed,base_source=source_hash(),fast_source=revision_hash()))
pipeline.logstep('Old J/O workers selectively stopped for authorized replacement','- **Did:** Activated separately pinned J/O routing, cancelled only old J/O real/sensitivity tasks '+str(ids)+', terminated only owned original-array J/O cal-unit subprocesses.\n- **Why:** Prevent stale writes before user-requested deletion.\n- **Model/biology/statistics:** Frozen other-model code/source remains '+source_hash()+'. Native baselines/shared training untouched.\n- **Result:** Detailed PID/argv audit logs/v3/jo_fast_transition.json. Interrupted calibration parents may show failed status but completed other-model chunks are retained and bounded repair skips them.\n- **Next:** Delete obsolete J/O outcomes, submit analytic replacement and amend existing gate/summary dependencies.')
clean_results()
r=json.loads(marker.read_text());r['state']='ready';atomic(marker,r)
print('TRANSITION_READY',json.dumps(r),flush=True)
