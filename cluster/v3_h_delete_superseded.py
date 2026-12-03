"""One-off deletion of superseded H outputs (user decision 2026-11-04).

Deleted: legacy H model outputs (simulation and real) and fresh H strata 54-131
(non-comparable binary/donor-stress designs). Kept: fresh H strata 0-53 (independent validation),
H_score_v1 real outputs, shared-count H run, every other model, and the generator named "H"
inside other models' simulation folders. Requires the legacy null-cost archive to exist first.
"""
import json,os,shutil,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
CAL=ROOT/"simulations/results/v3_calibration"
FRESH=ROOT/"simulations/results/v3_H_score/confirmation"
targets=[CAL/"confirmation/permutation/analytic/H",CAL/"confirmation/attempts/H",
         CAL/"confirmation_initial_1533239/permutation/analytic/H"]
for base in ("benchmarks/results/cuomo_pseudotime","benchmarks/results/cuomo_day0_day3_v3"):
    for view in ("","sensitivity/training","sensitivity/heldout","sensitivity/reads_half","sensitivity/reads_quarter"):
        targets.append(ROOT/base/view/"models/H")
targets += [FRESH/f"stratum_{i:03d}" for i in range(54,132)]
index=json.loads((ROOT/"logs/v3/H_legacy_null_archive/index.json").read_text())
assert len(index["cases"])==10 and all(c["reused_without_archived_cost"]==0 for c in index["cases"])
for t in targets:
    # Guards: model-H folders only (never coverage_X/H generator folders) and fresh strata >=54.
    if t.name=="H":assert t.parent.name in ("analytic","attempts","models"),t
    else:assert t.parent==FRESH and int(t.name.split("_")[1])>=54,t
    assert ROOT in t.parents
log=[]
for t in targets:
    if not t.exists():log.append(dict(path=str(t.relative_to(ROOT)),existed=False));continue
    files=0;size=0
    for dp,_,fs in os.walk(t):
        for f in fs:
            files+=1
            try:size+=os.lstat(os.path.join(dp,f)).st_size
            except OSError:pass
    shutil.rmtree(t)
    log.append(dict(path=str(t.relative_to(ROOT)),existed=True,files=files,bytes=size))
    print("DELETED",t.relative_to(ROOT),files,size,flush=True)
dest=ROOT/"logs/v3/H_deletion_20261104.json"
dest.write_text(json.dumps(dict(time=time.time(),reason="user decision: keep only comparable H (fresh strata 0-53, shared counts, real H_score_v1); legacy H superseded",
    kept=["simulations/results/v3_H_score/confirmation/stratum_000..053","simulations/results/v3_H_score/confirmation/gate.json (132-stratum record, unchanged)",
          "simulations/results/v3_H_score/shared_counts","*/models/H_score_v1","logs/v3/H_legacy_null_archive"],
    deleted=log,total_files=sum(x.get("files",0) for x in log),total_bytes=sum(x.get("bytes",0) for x in log)),indent=2))
print("DELETION_DONE",sum(x.get("files",0) for x in log),sum(x.get("bytes",0) for x in log),flush=True)
