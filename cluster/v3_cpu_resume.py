"""CPU-only redistribution: frozen baseline kernels and original D real_view body."""
import argparse, ast, hashlib, inspect, json, multiprocessing as mp, os, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
EXPECTED_PIPELINE="45d24bbfbd622aae1470898a40f70db9ea678f83a1ff723983f1fa4f631c1dee"
CASES={0:(51,"reads_half","linear"),1:(55,"reads_half","spline"),2:(70,"reads_quarter","linear"),3:(74,"reads_quarter","spline"),4:(103,"reads_half",None)}
def pipeline():
    import cluster.v3_pipeline as p
    if hashlib.sha256((ROOT/"cluster/v3_pipeline.py").read_bytes()).hexdigest()!=EXPECTED_PIPELINE:
        raise RuntimeError("Original orchestration changed; review before resume")
    p.config()
    return p
def select_queue(p,queue):
    # Change only the OUTER chunk iterator; preserve every original work/seed/provenance statement.
    tree=ast.parse(inspect.getsource(p.real_view))
    fn=tree.body[0]
    loops=[n for n in fn.body if isinstance(n,ast.For) and isinstance(n.target,ast.Name) and n.target.id=="chunk"]
    if len(loops)!=1 or ast.unparse(loops[0].iter)!="range(math.ceil(len(master) / 25))":
        raise RuntimeError("Unexpected real_view chunk loop")
    loops[0].iter=ast.parse("iter(_cpu_chunk_queue.get, None)",mode="eval").body
    ast.fix_missing_locations(tree)
    p.__dict__["_cpu_chunk_queue"]=queue
    exec(compile(tree,"<cpu-only-original-real-view>","exec"),p.__dict__)
    return p.real_view
def d_worker(queue,index):
    p=pipeline()
    fn=select_queue(p,queue)
    bad=fn("D","day0_day3","reads_half",workers=1)
    print("D_WORKER_DONE",index,bad,flush=True)
    if bad:raise RuntimeError("D chunks failed: "+str(bad))
def d_run(workers):
    p=pipeline()
    out=p.result_root("day0_day3","reads_half")/"models/D"
    total=__import__("math").ceil(len(p.pd.read_csv(p.PRIMARY/"input/genes.tsv",sep="\t"))/25)
    pending=[c for c in range(total) if not (out/f"chunk_{c:04d}.json").exists()]
    ctx=mp.get_context("spawn");queue=ctx.Queue()
    for c in pending:queue.put(c)
    for _ in range(workers):queue.put(None)
    procs=[ctx.Process(target=d_worker,args=(queue,i)) for i in range(workers)]
    print("D_QUEUE",pending,"workers",workers,flush=True)
    for proc in procs:proc.start()
    for proc in procs:proc.join()
    failures=[proc.exitcode for proc in procs if proc.exitcode!=0]
    if failures:raise RuntimeError("D worker failures: "+str(failures))
def plan():
    p=pipeline();rows=[]
    for slot,(old,view,var) in CASES.items():
        out=p.result_root("pseudotime" if var else "day0_day3",view)/("baselines" if var else "models")/("daesc_mix_"+var if var else "D")
        folder=out/"native"/("daesc_mix_"+var) if var else out
        files=list(folder.glob("gene_*.rds" if var else "gene_*.json"))
        rows.append(dict(slot=slot,old_job="1533280_"+str(old),view=view,variant=var,genes_saved=len(files),chunks_saved=len(list(out.glob("chunk_*.json"))),cpu=8,mem_gb=64))
    print(json.dumps(dict(plan=rows,statistical_source=p.source_hash(),pipeline=EXPECTED_PIPELINE),indent=2))
def main():
    ap=argparse.ArgumentParser();ap.add_argument("command",choices=["plan","run"]);ap.add_argument("--task",type=int);ap.add_argument("--workers",type=int,default=8);args=ap.parse_args()
    if args.command=="plan":plan();return
    slot=args.task if args.task is not None else int(os.environ["SLURM_ARRAY_TASK_ID"])
    old,view,var=CASES[slot]
    p=pipeline()
    allocated=int(os.environ.get("SLURM_CPUS_PER_TASK",args.workers))
    if args.workers>allocated:raise RuntimeError("Workers exceed allocation")
    print("CPU_RESUME_START",slot,old,args.workers,time.time(),flush=True)
    if var:
        bad=p.baseline_view("daesc_mix",var,"pseudotime",view,workers=args.workers)
        if bad:raise RuntimeError("Failed baseline chunks: "+str(bad))
    else:d_run(args.workers)
    p.atomic(ROOT/"logs/v3"/("cpu-resume-"+os.environ.get("SLURM_ARRAY_JOB_ID","local")+"_"+str(slot)+".json"),
        dict(slot=slot,old_job="1533280_"+str(old),workers=args.workers,complete=True,ended=time.time(),source=p.source_hash()))
    print("CPU_RESUME_COMPLETE",slot,flush=True)
if __name__=="__main__":main()
