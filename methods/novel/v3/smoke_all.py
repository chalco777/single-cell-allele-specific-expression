"""Local20-gene software smoke. Per-model logs, atomic chunks, no cluster submission."""
import argparse,concurrent.futures,subprocess,os,time
from . import MODELS
from .data import ROOT,PRIMARY
from .persistence import atomic
def one(args):
    model,b,cap=args;log=PRIMARY/"smoke"/("smoke_"+model+".log");log.parent.mkdir(parents=True,exist_ok=True)
    cmd=[os.sys.executable,"-B","-m","methods.novel.v3.run","fit","--model",model,"--smoke","--limit","20","--limit-cells",str(cap),"--resamples",str(b)]
    with log.open("a") as f:
        began=time.perf_counter();result=subprocess.run(cmd,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,env={**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","NUMEXPR_NUM_THREADS":"1"})
    return dict(model=model,exit_code=result.returncode,seconds=time.perf_counter()-began,log=str(log))
def main():
    p=argparse.ArgumentParser();p.add_argument("--workers",type=int,default=4);p.add_argument("--resamples",type=int,default=199);p.add_argument("--cell-cap",type=int,default=1000);a=p.parse_args()
    outcomes=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures=[pool.submit(one,(m,a.resamples,a.cell_cap)) for m in MODELS]
        for future in concurrent.futures.as_completed(futures):
            row=future.result();outcomes.append(row);print(row,flush=True)
            atomic(PRIMARY/"smoke"/"process_status.json",outcomes)
    from .timing import report
    report()
if __name__=="__main__":main()
