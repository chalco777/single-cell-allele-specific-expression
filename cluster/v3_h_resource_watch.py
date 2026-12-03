"""Give H score real tasks idle capacity while preserving all existing allocations."""
import json,os,subprocess,time
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from cluster import v3_resources as r
def main():
    os.chdir(ROOT)
    reg=json.loads((ROOT/"logs/v3/h_score_revision.json").read_text())
    target_id=reg["jobs"]["real"]
    while True:
        groups=r.census()
        target=next((g for g in groups if g["job"]==target_id),None)
        if target is None:return
        if target["pending"]:
            cap=r.spare_cap(groups,target)
            if cap>=1 and cap!=target["throttle"]:
                bound=r.envelope(groups,{target_id:cap})
                if bound["cpus"]<=r.CPU_LIMIT and bound["memory_mb"]<=r.MEM_LIMIT:
                    subprocess.run(["scontrol","update","JobId="+target_id,"ArrayTaskThrottle="+str(cap)],check=True)
                    print("H_SCORE_CAP",target["throttle"],cap,json.dumps(bound),flush=True)
        time.sleep(30)
if __name__=="__main__":main()
