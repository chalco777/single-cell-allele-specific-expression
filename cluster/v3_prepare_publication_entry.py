"""Prepare an isolated WorkDir for pending summary1535411. No fits/job submission.

The saved sbatch script uses relative cluster/env.sh and cluster/v3_h_score.py.
The latter is a report-only entry wrapper here; the scientific H runner and its
revision fingerprint remain byte-identical in the project root.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

JOB="1535411"


def prepare(root,batch_script=None):
    root=Path(root).resolve();entry=root/"logs/v3"/("publication_entry_"+JOB)
    tracked=sorted((root/"methods/novel/v3").glob("*.py"))
    tracked += [root/p for p in ("cluster/v3_pipeline.py","cluster/v3_cpu_resume.py","cluster/v3_h_score.py",
        "benchmarks/PROTOCOL_v3.md","benchmarks/PROTOCOL_v3_H_SCORE.md","logs/v3/h_score_revision.json") if (root/p).exists()]
    def hashes():return {str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in tracked}
    before=hashes()
    batch=batch_script if batch_script is not None else subprocess.check_output(["scontrol","write","batch_script",JOB,"-"],text=True)
    required=['source cluster/env.sh','conda activate "$PWD/.envs/cluster-main"','python -B cluster/v3_h_score.py "${1:?stage}"']
    if not all(s in batch for s in required):raise RuntimeError("Submitted summary script changed; inspect its relative paths")
    if entry.exists() and not (entry/"audit.json").exists():raise RuntimeError("Unrecognized existing entry directory")
    (entry/"cluster").mkdir(parents=True,exist_ok=True)
    for link,target in ((entry/"cluster/env.sh",root/"cluster/env.sh"),(entry/".envs",root/".envs"),
                        (entry/".r-library-cluster",root/".r-library-cluster"),(entry/"logs",root/"logs")):
        if link.is_symlink():
            if os.readlink(link)!=str(target):raise RuntimeError("Unexpected existing entry symlink")
        elif link.exists():raise RuntimeError("Unexpected existing entry file")
        else:link.symlink_to(target,target_is_directory=target.is_dir())
    wrapper='''"""Report-only entry for SLURM summary1535411; scientific H runner is elsewhere."""
import json,os,sys
from pathlib import Path
ROOT=Path(ROOT_LITERAL)
if sys.argv[1:] != ["summary"]:
    raise SystemExit("This entry accepts summary only; no model or gate execution")
if os.environ.get("REPORT_ENTRY_VERIFY_ONLY")=="1":
    print(json.dumps(dict(verified=True,job="1535411",root=str(ROOT),python=sys.executable,
        report=str(ROOT/"cluster/v3_publication_summary.py"),no_report_executed=True)))
    raise SystemExit(0)
if os.environ.get("SLURM_JOB_ID")!="1535411":
    raise SystemExit("Publication entry is bound to existing summary job1535411")
os.chdir(ROOT)
os.execv(sys.executable,[sys.executable,"-B",str(ROOT/"cluster/v3_publication_summary.py"),"--root",str(ROOT)])
'''.replace("ROOT_LITERAL",repr(str(root)))
    compile(wrapper,str(entry/"cluster/v3_h_score.py"),"exec")
    (entry/"cluster/v3_h_score.py").write_text(wrapper)
    (entry/"submitted_script.sh").write_text(batch)
    after=hashes()
    if before!=after:raise RuntimeError("Scientific files changed externally while preparing entry")
    audit=dict(job=JOB,root=str(root),working_directory=str(entry),strategy="isolated pending-job WorkDir; exact submitted script retained",
        report="cluster/v3_publication_summary.py",output="benchmarks/results/v3_publication",gate_filters_collection=False,
        new_fitting_jobs=0,new_figures=0,scientific_files_unchanged=True,scientific_sha256=after,
        planned_resources=dict(cpus=4,memory_mib=16384),scheduler_update_applied=False)
    (entry/"audit.json").write_text(json.dumps(audit,indent=2))
    print(json.dumps(audit,indent=2));return entry


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    a=p.parse_args();prepare(a.root)
