"""Resume the audited Cuomo jobs, with checkpointed tasks and a ten-worker budget."""
import argparse, concurrent.futures, datetime, fcntl, json, os, subprocess, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
ENV=os.environ.copy()
ENV.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",VECLIB_MAXIMUM_THREADS="1",
           NUMEXPR_NUM_THREADS="1",R_LIBS_USER=str(ROOT/".r-library"),MPLCONFIGDIR=str(ROOT/".mplconfig"),PYTHONUNBUFFERED="1")
PY=str(ROOT/".envs/ase-novel/bin/python");SC=str(ROOT/".envs/scdali/bin/python")
MAIN="data/processed/cuomo/benchmark_day0_day3";OUT="benchmarks/results/cuomo_day0_day3/all"
SEL="benchmarks/cuomo_common500_20261030.tsv"
def event(**record):
    record["utc"]=datetime.datetime.now(datetime.timezone.utc).isoformat()
    with (ROOT/"logs/cuomo_resume_events.jsonl").open("a") as h:
        h.write(json.dumps(record)+"\n");h.flush();os.fsync(h.fileno())
def run(name,command):
    path=ROOT/"logs"/(name+".log")
    with path.open("ab") as h:
        h.write(("\n=== RESUME "+datetime.datetime.now(datetime.timezone.utc).isoformat()+" ===\n").encode());h.flush()
        start=time.monotonic();p=subprocess.Popen(command,cwd=ROOT,env=ENV,stdout=h,stderr=subprocess.STDOUT)
        event(job=name,event="started",pid=p.pid,command=command)
        code=p.wait()
        event(job=name,event="exited",pid=p.pid,exit_code=code,seconds=time.monotonic()-start)
    if code:raise RuntimeError(f"{name}: exit {code}; see {path}")
def native(method,cores,selection):
    cmd=["Rscript","benchmarks/run_native.R",MAIN,OUT,method,str(cores),"2707"]
    if selection:cmd.append(selection)
    run("cuomo_"+method+"_all",cmd)
def simulation_lane():
    run("v2_calibration_stable",[PY,"-m","simulations.run_calibration","--workers","3","--families","200","--out","simulations/results/v2_calibration_stable"])
    for coverage in (3,10,30):
        source=f"simulations/results/v2_calibration_stable/coverage_{coverage}"
        dest=source+"/baselines"
        run(f"sim_cov{coverage}_scdali",[SC,"-m","benchmarks.run_cuomo_python",source,dest,"scdali","--workers","3"])
        for method in ("airpart","daesc_bb","daesc_mix"):
            run(f"sim_cov{coverage}_{method}",["Rscript","benchmarks/run_native.R",source,dest,method,"3"])
    run("cuomo_v2_summary",[PY,"-m","benchmarks.summarize_cuomo"])
def main():
    parser=argparse.ArgumentParser();parser.add_argument("--run",action="store_true");parser.add_argument("--all-genes",action="store_true")
    args=parser.parse_args()
    if not args.run:
        # The child owns a flock, so stale PID files cannot block a new launch.
        with (ROOT/"logs/cuomo_controller.log").open("ab") as h:
            cmd=[PY,str(Path(__file__).resolve()),"--run"]+(["--all-genes"] if args.all_genes else [])
            child=subprocess.Popen(cmd,cwd=ROOT,env=ENV,stdin=subprocess.DEVNULL,stdout=h,stderr=subprocess.STDOUT,start_new_session=True)
        print(json.dumps(dict(controller_pid=child.pid,log="logs/cuomo_controller.log")),flush=True);return
    lock=(ROOT/"logs/cuomo_resume.lock").open("a")
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    event(job="controller",event="started",pid=os.getpid(),scope="all2707" if args.all_genes else "common500")
    selection=None if args.all_genes else SEL
    novel=[PY,"-m","benchmarks.run_cuomo_python",MAIN,OUT,"novel","--workers","3"]
    if selection:novel+=["--priority",selection]
    # 3 novel + 3 simulation + 1 airpart + 1 DAESC-BB + 2 DAESC-Mix = 10.
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        futures=[pool.submit(run,"cuomo_novel_all",novel),pool.submit(simulation_lane),
                 pool.submit(native,"airpart",1,selection),pool.submit(native,"daesc_bb",1,selection),
                 pool.submit(native,"daesc_mix",2,selection)]
        errors=[]
        for future in concurrent.futures.as_completed(futures):
            try:future.result()
            except Exception as e:errors.append(repr(e));event(job="controller",event="lane_error",error=repr(e))
    run("cuomo_v2_summary",[PY,"-m","benchmarks.summarize_cuomo"])
    event(job="controller",event="finished",errors=errors)
    if errors:raise RuntimeError(errors)
if __name__=="__main__":main()
