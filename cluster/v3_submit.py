"""Submit a single pinned production calibration array, never any protected job."""
import json,os,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from methods.novel.v3.run import source_hash
from methods.novel.v3.persistence import atomic,digest
def main():
    os.chdir(ROOT)
    if not str(ROOT).startswith("/home/adrianc/sc2_project_20261030_full"):raise RuntimeError("Submit only in active remote project")
    out=ROOT/"logs/v3";out.mkdir(parents=True,exist_ok=True)
    source=source_hash();protocol=digest(ROOT/"benchmarks/PROTOCOL_v3.md")
    path=out/("submission_"+source[:12]+"_"+protocol[:8]+".json")
    if path.exists():raise RuntimeError("Production already registered: "+str(path))
    queue=subprocess.check_output(["squeue","-u","adrianc","-h","-o","%i|%j|%T|%C|%m"],text=True)
    if "v3-production-cal" in queue:raise RuntimeError("Existing v3 production array; inspect rather than duplicate")
    protected={}
    for job in (1533191,1533192,1533193,1533194):
        protected[str(job)]=subprocess.check_output(["scontrol","show","job",str(job),"-o"],text=True)
    for job in ("1533192","1533193"):
        if "ArrayTaskThrottle=4" not in protected[job]:raise RuntimeError("Authorized protected throttle not verified")
    env=f"ALL,V3_EXPECTED_SOURCE={source},V3_EXPECTED_PROTOCOL={protocol}"
    cmd=["sbatch","--parsable","--export="+env,"cluster/v3_production.slurm"]
    job=subprocess.check_output(cmd,text=True).strip().split(";")[0]
    value=dict(submitted_at=time.strftime("%Y-%m-%d %H:%M:%S %z"),active_root=str(ROOT),production_calibration=job,source=source,protocol=protocol,
        command=cmd,task_count=300,throttle=35,cpus_per_task=4,max_new_cpus=140,max_new_memory_gib=560,
        protected_snapshot=protected,queue_before_submission=queue,hard_calibration_gate="unchanged",full_cell_smoke="skipped by explicit user instruction")
    atomic(path,value);atomic(out/"active-production.json",value)
    with (ROOT/"PROGRESS.md").open("a") as f:
        f.write(f"\n## [{time.strftime('%Y-%m-%d %H:%M')}] Production calibration submitted\n- **Did:** Submitted new v3 array{job},300 tasks with35 concurrent4-CPU/16GiB work units on defq610. Source/protocol pinned; protected chain inspected, only explicit array throttle4 updates retained.\n- **Why:** User requests production directly, skipping full-cell smoke.\n- **Model/biology/statistics:**200 independent13-feature families per coverage/generator,26-gene atomic chunks,2000 null plus600 alternative tests where applicable; analytic-first and BC resampling with unchanged type-I/FDR gates. No real inference before calibration.\n- **Result:**Job{job}; manifest{path.relative_to(ROOT)}. Existing jobs neither cancelled nor resubmitted, outputs untouched. New allocation<=140CPUs/560GiB; protected phase<=40CPUs/256GiB.\n- **Next:** Gated pseudotime baselines and heldout/downsampling; reuse protected secondary baseline sensitivities; afterany/completeness final report.\n")
    print(json.dumps(dict(job_id=job,manifest=str(path.relative_to(ROOT)),source=source,protocol=protocol)),flush=True)
if __name__=="__main__":main()
