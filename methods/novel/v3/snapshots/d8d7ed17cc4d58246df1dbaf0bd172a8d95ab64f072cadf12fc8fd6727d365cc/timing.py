"""Measured20-gene cost report with censoring and worst-case precision bounds."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from . import MODELS
from .data import PRIMARY,ROOT
from .persistence import atomic
from .simulation import GENERATORS

def report(full=False):
    rows=[];calibration_features=3*len(GENERATORS)*2600
    for model in MODELS:
        folder=PRIMARY/("smoke_full" if full else "smoke")/model
        if not full and model=="H" and (PRIMARY/"smoke_analytic"/model).exists():folder=PRIMARY/"smoke_analytic"/model
        paths=sorted(folder.glob("chunk_*.json"))
        results=[r for p in paths for r in json.loads(p.read_text())["rows"]]
        valid=[r for r in results if r.get("pvalue") is not None]
        if not valid:
            rows.append(dict(model=model,completed=len(results),valid=0,status="pending_or_failed"));continue
        ds=[r["diagnostics"] for r in valid]
        null=float(np.median([d["null_seconds"] for d in ds]));draws=float(np.median([d["resamples"] for d in ds]))
        pilot=float(np.median([d["pilot_seconds"] for d in ds]));seq=float(np.median([d["seconds_per_resample"] for d in ds]))
        comparison={}
        for scheme in ("parametric_fixed","parametric"):
            vals=[d["timing_comparison"][scheme]["seconds_per_resample"] for d in ds if scheme in d.get("timing_comparison",{})]
            comparison[scheme]=float(np.median(vals)) if vals else None
        capped=sum(d["stopping"]=="precision_cap" for d in ds)
        row=dict(model=model,completed=len(results),valid=len(valid),null_seconds=null,observed_seconds_per_resample=seq,
            median_resamples=draws,pilot_seconds=pilot,capped_genes=capped,
            analytic_available=sum(d.get("analytic") is not None and d["analytic"].get("pvalue") is not None for d in ds),
            calibration_features_per_model=calibration_features,software_smoke_cell_cap=None if full else 1000)
        for scheme,cost in comparison.items():
            row[scheme+"_seconds_per_resample"]=cost
            if cost is not None:
                row[scheme+"_real2707_cpu_h_observed"]=2707*(null+pilot+draws*cost)/3600
                row[scheme+"_real2707_cpu_h_precision_cap"]=2707*(null+(32+99999)*cost)/3600
                row[scheme+"_calibration_cpu_h_observed"]=calibration_features*(null+pilot+draws*cost)/3600
                row[scheme+"_calibration_cpu_h_precision_cap"]=calibration_features*(null+(32+9999)*cost)/3600
        row["projection_limit"]=("Full-cell cluster smoke;20 representative genes; capped draws right-censored." if full else "1000-cell software smoke; full-count extrapolation unvalidated; capped draws right-censored; hardware differs from baselines.")
        rows.append(row)
    df=pd.DataFrame(rows);out=PRIMARY/("timing_full" if full else "timing");out.mkdir(parents=True,exist_ok=True)
    df.to_csv(out/"smoke20.csv",index=False)
    baselines={"scDALI":2.5,"airpart":4.,"DAESC-BB":26.,"DAESC-Mix":70.}
    atomic(out/"smoke20.json",dict(models=rows,baseline_seconds_per_gene=baselines,
        baseline_cpu_hours_2707={k:v*2707/3600 for k,v in baselines.items()},
        full_job_submission_ready=False))
    (out/"smoke20.md").write_text("# v3 smoke timing — development only\n\n"+df.to_csv(index=False)+"\n\nBaseline reference CPU-hours for2707 genes: "+str({k:round(v*2707/3600,2) for k,v in baselines.items()})+
        "\n\nNo calibration/superiority gate follows from runtime. Full-data projections remain uncertain until cluster timing on full cells. Refit vs fixed-null times are each measured in three independent draws per gene; sequential medians at the cap are censored.\n")
    print(df.to_string(index=False))
if __name__=="__main__":
    import sys
    report(full="--full" in sys.argv)
