"""Install the report-only summary dispatch without changing any fit function.

No scheduler commands or fitting. The pending job's manual hold/dependencies are
managed separately. The CPU-resume checksum is updated only after AST equality
of every non-main pipeline statement has been established.
"""
import argparse
import ast
import datetime
import hashlib
import json
import os
from pathlib import Path

ORIGINAL="ccdad0a4c17dd29a8bfb3d478a0cb63939a0c33e86822825dccc28d9906681ba"
OLD='    elif args.command=="task":stage_task(args.stage)'
NEW='''    elif args.command=="task" and args.stage=="summary":
        # Reporting is independent of the gate; no fit repair or figure path.
        os.execv(sys.executable,[sys.executable,"-B",str(ROOT/"cluster/v3_publication_summary.py"),"--root",str(ROOT)])
'''+OLD


def digest(data):return hashlib.sha256(data).hexdigest()


def fit_hashes(root):
    files=sorted((root/"methods/novel/v3").glob("*.py"))
    files += [root/p for p in ("benchmarks/PROTOCOL_v3.md","benchmarks/PROTOCOL_v3_JO_FAST.md",
              "methods/novel/v3/baseline_native.R","cluster/v3_export_native.R") if (root/p).exists()]
    return {str(p.relative_to(root)):digest(p.read_bytes()) for p in files}


def install(root,check=False):
    root=Path(root).absolute();pipeline=root/"cluster/v3_pipeline.py";resume=root/"cluster/v3_cpu_resume.py"
    before=pipeline.read_bytes();old=before.decode();cpu=resume.read_bytes()
    if NEW in old:
        print("Report-only summary dispatch already installed",digest(before));return
    if digest(before)!=ORIGINAL:raise RuntimeError("Pipeline changed externally; inspect before installing")
    if old.count(OLD)!=1:raise RuntimeError("Unexpected CLI dispatch")
    new=old.replace(OLD,NEW)
    def nonmain(text):return [ast.dump(n,include_attributes=False) for n in ast.parse(text).body if not isinstance(n,ast.FunctionDef) or n.name!="main"]
    if nonmain(old)!=nonmain(new):raise RuntimeError("Non-report pipeline code changed")
    newhash=digest(new.encode());cpuold=f'EXPECTED_PIPELINE="{ORIGINAL}"';cpunew=f'EXPECTED_PIPELINE="{newhash}"'
    if cpu.decode().count(cpuold)!=1:raise RuntimeError("Unexpected CPU-resume pipeline pin")
    newcpu=cpu.decode().replace(cpuold,cpunew)
    # Removing the pin assignment must leave the entire wrapper AST identical.
    def nonpin(text):return [ast.dump(n,include_attributes=False) for n in ast.parse(text).body if not (isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="EXPECTED_PIPELINE" for t in n.targets))]
    if nonpin(cpu.decode())!=nonpin(newcpu):raise RuntimeError("CPU-only fitting wrapper changed")
    hashes=fit_hashes(root)
    audit=dict(old_pipeline_sha256=ORIGINAL,new_pipeline_sha256=newhash,
               nonmain_ast_identical=True,cpu_wrapper_unchanged_except_pin=True,fit_source_hashes_before=hashes,
               job_id="1533282",manual_hold="preserve per user",new_fit_jobs=0,new_figures=0,
               report_entry="cluster/v3_publication_summary.py",output="benchmarks/results/v3_publication")
    if check:
        print(json.dumps(audit,indent=2));return
    stamp=datetime.datetime.now().strftime("%Y%m%dT%H%M%S")
    backup=root/"logs/v3"/("report_upgrade_"+stamp);backup.mkdir(parents=True,exist_ok=False)
    (backup/"v3_pipeline.py").write_bytes(before);(backup/"v3_cpu_resume.py").write_bytes(cpu)
    for p,data in ((pipeline,new.encode()),(resume,newcpu.encode())):
        tmp=p.with_name(p.name+".report.tmp");tmp.write_bytes(data);os.replace(tmp,p)
    after=fit_hashes(root)
    if after!=hashes:raise RuntimeError("Statistical source changed externally during installation")
    audit["fit_source_hashes_after"]=after;audit["fit_source_unchanged"]=True
    audit["backup_path"]=str(backup.relative_to(root))
    (backup/"audit.json").write_text(json.dumps(audit,indent=2))
    print(json.dumps(audit,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1]);p.add_argument("--check",action="store_true")
    a=p.parse_args();install(a.root,a.check)
