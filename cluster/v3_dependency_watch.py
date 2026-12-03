"""Keep summary1533282 live if protected afterok descendants never become runnable."""
import json,os,re,subprocess,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SUMMARY="1533282"
PROTECTED=("1533190","1533191","1533192","1533193","1533194")
def call(args):
    p=subprocess.run(args,cwd=ROOT,text=True,capture_output=True,timeout=45)
    return p.stdout,p.returncode
def control(job):
    text,code=call(["scontrol","show","job",job,"-o"])
    def field(name):
        match=re.search(r"(?:^|\s)"+name+r"=(\S+)",text)
        return match.group(1) if match else ""
    return dict(raw=text,state=field("JobState"),reason=field("Reason"),dependency=field("Dependency"),code=code)
def snapshot():
    result={}
    for job in PROTECTED:
        rec=control(job);acct,_=call(["sacct","-j",job,"-X","-nP","--format=JobIDRaw,State"])
        states=[line.split("|")[1].split()[0] for line in acct.splitlines() if "|" in line]
        rec["failed"]=any(any(s.startswith(x) for x in ("FAILED","CANCELLED","TIMEOUT","OUT_OF_MEMORY","NODE_FAIL","BOOT_FAIL")) for s in states)
        rec["parents"]=re.findall(r"afterok:(\d+)",rec["dependency"])
        result[job]=rec
    return result
def dead(job,snap,seen=None):
    seen=set() if seen is None else seen
    if job in seen:return False
    seen.add(job);r=snap.get(job,{})
    return r.get("reason")=="DependencyNeverSatisfied" or any(snap.get(p,{}).get("failed",False) or dead(p,snap,seen.copy()) for p in r.get("parents",[]))
def atomic(path,value):
    tmp=path.with_name(path.name+"."+str(os.getpid())+".tmp");tmp.write_text(json.dumps(value,indent=2)+"\n");os.replace(tmp,path)
def note(message):
    with (ROOT/"logs/v3/dependency-watch.log").open("a") as f:f.write(time.strftime("%Y-%m-%d %H:%M:%S")+" "+message+"\n")
def main():
    os.chdir(ROOT);began=time.time()
    while True:
        try:
            summary=control(SUMMARY)
            if summary["code"] or summary["state"]!="PENDING":note("Summary no longer pending: "+summary["state"]);return
            snap=snapshot();impossible=[job for job in PROTECTED if dead(job,snap)]
            if impossible:
                dependency=summary["dependency"]
                remaining=[]
                for part in dependency.split(","):
                    match=re.match(r"(afterany|afterok):(\d+)",part)
                    if match and match.group(2) not in impossible:remaining.append(match.group(1)+":"+match.group(2))
                newdep=",".join(remaining) if remaining else "0"
                if newdep!=dependency and any(job in dependency for job in impossible):
                    out,code=call(["scontrol","update","JobId="+SUMMARY,"Dependency="+newdep])
                    if code:raise RuntimeError(out or "scontrol update failed")
                    labels={"1533191":"v2 calibration","1533192":"v2 simulation baselines","1533193":"day0/day3 baseline heldout/downsampling","1533194":"v2 ablation"}
                    marker=dict(summary=SUMMARY,updated_at=time.strftime("%Y-%m-%d %H:%M:%S"),unavailable_jobs=impossible,
                        comparisons={labels[j]:"unavailable: protected DependencyNeverSatisfied" for j in impossible if j in labels},
                        action="Removed only impossible dependencies from the summary; no protected job modified")
                    atomic(ROOT/"logs/v3/protected_unavailable.json",marker);note(json.dumps(marker))
                    with (ROOT/"PROGRESS.md").open("a") as f:f.write("\n## ["+time.strftime("%Y-%m-%d %H:%M")+"] Summary dead-dependency recovery\n- **Did:** Removed impossible protected dependencies only from summary1533282.\n- **Why:** Prevent permanent pending state after protected upstream failure.\n- **Result:** Unavailable comparisons recorded in logs/v3/protected_unavailable.json; protected jobs unchanged.\n- **Next:** Summary waits on remaining afterany dependencies and reports unavailable comparisons.\n")
            if all(r["state"] not in ("PENDING","RUNNING","COMPLETING","CONFIGURING","SUSPENDED") or dead(j,snap) for j,r in snap.items()):
                note("Protected chain terminal or explicitly unavailable; watchdog complete");return
            if time.time()-began>6*86400:
                job,code=call(["sbatch","--parsable","--dependency=afterany:"+os.environ["SLURM_JOB_ID"],"cluster/v3_dependency_watch.slurm"])
                if code:raise RuntimeError("Could not renew watchdog")
                note("Watchdog renewed afterany as "+job.strip());return
        except Exception as exc:note("Transient watch error: "+repr(exc))
        time.sleep(60)
if __name__=="__main__":main()
