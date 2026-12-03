"""Production calibration work unit: two independent families, all generators/models."""
import concurrent.futures,hashlib,json,os,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from methods.novel.v3.run import source_hash
from methods.novel.v3.persistence import atomic,digest
from methods.novel.v3.simulation import GENERATORS
MODELS=("A","B","C","D","M","O","E","H","I","N","F","J")
def one(payload):
    model,generator,coverage,chunk,stage,scheme,engine,maximum=payload
    job=os.environ.get("SLURM_ARRAY_JOB_ID","local");task=os.environ.get("SLURM_ARRAY_TASK_ID","0")
    logs=ROOT/"logs/v3";logs.mkdir(parents=True,exist_ok=True)
    path=logs/(f"production-{job}_{task}-{model}-{generator}-{scheme}-{engine}.txt")
    cmd=[sys.executable,"-B","-m","methods.novel.v3.calibrate","--stage",stage,"--model",model,"--coverage",str(coverage),
        "--generator",generator,"--chunk",str(chunk),"--scheme",scheme,"--engine",engine,"--resamples",str(maximum)]
    began=time.perf_counter()
    with path.open("a") as f:
        result=subprocess.run(cmd,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,env={**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","NUMEXPR_NUM_THREADS":"1"})
    return dict(model=model,generator=generator,coverage=coverage,chunk=chunk,scheme=scheme,engine=engine,
        exit_code=result.returncode,seconds=time.perf_counter()-began,log=str(path.relative_to(ROOT)))
def main():
    if os.environ.get("V3_EXPECTED_SOURCE") and source_hash()!=os.environ["V3_EXPECTED_SOURCE"]:raise RuntimeError("Production source changed")
    if os.environ.get("V3_EXPECTED_PROTOCOL") and digest(ROOT/"benchmarks/PROTOCOL_v3.md")!=os.environ["V3_EXPECTED_PROTOCOL"]:raise RuntimeError("Production protocol changed")
    task=int(os.environ["SLURM_ARRAY_TASK_ID"]);coverage=(3,10,30)[task//100];chunk=task%100
    models=tuple(os.environ.get("V3_MODELS",",".join(MODELS)).split(","))
    scheme=os.environ.get("V3_SCHEME","permutation");force_engine=os.environ.get("V3_ENGINE")
    jobs=[(m,g,coverage,chunk,"confirmation",scheme,force_engine or ("analytic" if m in ("A","E","M","H") else "sequential"),9999) for g in GENERATORS for m in models]
    workers=min(4,int(os.environ.get("SLURM_CPUS_PER_TASK",4)));rows=[]
    status=ROOT/"logs/v3"/("production-status-"+os.environ.get("SLURM_ARRAY_JOB_ID","local")+"_"+str(task)+".json")
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        for future in concurrent.futures.as_completed([pool.submit(one,p) for p in jobs]):
            row=future.result();rows.append(row);print(json.dumps(row),flush=True)
            atomic(status,dict(source=source_hash(),task=task,coverage=coverage,chunk=chunk,completed=len(rows),expected=len(jobs),results=rows))
    if any(r["exit_code"]!=0 for r in rows):raise SystemExit("At least one work unit failed; chunks retained for selective resume")
if __name__=="__main__":main()
