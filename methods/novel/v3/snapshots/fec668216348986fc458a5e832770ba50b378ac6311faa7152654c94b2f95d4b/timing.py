"""Measured20-gene cost report; capped smoke and conditional projections are explicit."""
import json,sys
import numpy as np
import pandas as pd
from . import MODELS
from .data import PRIMARY
from .persistence import atomic

def report(full=False):
    rows=[];features=3*18*2600
    for model in MODELS:
        folder=PRIMARY/("smoke_full" if full else "smoke")/model
        if not full and model=="H" and (PRIMARY/"smoke_analytic"/model).exists():folder=PRIMARY/"smoke_analytic"/model
        results=[r for p in sorted(folder.glob("chunk_*.json")) for r in json.loads(p.read_text())["rows"]]
        valid=[r for r in results if r.get("pvalue") is not None]
        if not valid:rows.append(dict(model=model,completed=len(results),valid=0,status="pending_or_failed"));continue
        ds=[r["diagnostics"] for r in valid]
        med=lambda key:float(np.median([d.get(key,0.) for d in ds]))
        null=med("null_seconds");draws=med("resamples");pilot=med("pilot_seconds");seq=med("seconds_per_resample")
        available=sum(d.get("analytic") is not None and d["analytic"].get("pvalue") is not None for d in ds)
        analytic=model in ("A","E","M","H") and available==len(valid)
        primary=null+med("analytic_seconds") if analytic else null+pilot+draws*seq
        row=dict(model=model,completed=len(results),valid=len(valid),null_s=null,
            analytic_s=med("analytic_seconds") if analytic else None,analytic_available=available,
            primary_route="analytic_candidate_UNVALIDATED" if analytic else ds[0]["resampling"],
            primary_median_draws=0. if analytic else draws,observed_fallback_median_draws=draws if draws else None,
            observed_draw_s=seq,primary_projected_2707_cpu_h=2707*primary/3600,
            primary_projected_calibration_cpu_h=features*primary/3600,
            capped_genes=sum(d["stopping"]=="precision_cap" for d in ds),
            calibration_features=features,cell_cap=None if full else 1000,maximum_observed_ncell=max(r.get("ncell",0) for r in valid))
        for scheme,label in (("parametric_fixed","fixed_null"),("parametric","refit")):
            vals=[d["timing_comparison"][scheme]["seconds_per_resample"] for d in ds if scheme in d.get("timing_comparison",{})]
            cost=float(np.median(vals)) if vals else None;row[label+"_draw_s"]=cost
            if cost is not None:
                # A common100-draw budget allows comparison without claiming unmeasured stopping counts.
                row[label+"_2707_cpu_h_at100draws"]=2707*(null+(32+100)*cost)/3600
                row[label+"_2707_cpu_h_at99999draws"]=2707*(null+(32+99999)*cost)/3600
                row[label+"_calibration_cpu_h_at100draws"]=features*(null+(32+100)*cost)/3600
                row[label+"_calibration_cpu_h_at9999draws"]=features*(null+(32+9999)*cost)/3600
        row["projection_limit"]=("Full-cell20-gene cluster smoke; BC caps are right-censoring, not predicted stopping counts." if full else
            "1000-cell software smoke; full-count/hardware extrapolation unvalidated. Calibration has500 cells; projection is a cost proxy, not measured calibration runtime.")
        rows.append(row)
    df=pd.DataFrame(rows);out=PRIMARY/("timing_full" if full else "timing");out.mkdir(parents=True,exist_ok=True)
    df.to_csv(out/"smoke20.csv",index=False)
    baseline={"scDALI":2.5,"airpart":4.,"DAESC-BB":26.,"DAESC-Mix":70.}
    atomic(out/"smoke20.json",dict(models=rows,baseline_seconds_per_gene=baseline,
        baseline_cpu_hours_2707={k:v*2707/3600 for k,v in baseline.items()},
        full_job_submission_ready=bool(full and all(r.get("completed",0)>=20 and r.get("valid",0)==20 for r in rows)),
        interpretation="Runtime only. All hard statistical gates remain untested. Analytic projections conditional on passing calibration; no superiority claim."))
    cols=["model","valid","null_s","primary_route","primary_median_draws","observed_draw_s","fixed_null_draw_s","refit_draw_s","primary_projected_2707_cpu_h","primary_projected_calibration_cpu_h"]
    view=df.reindex(columns=cols)
    lines=["# v3 smoke timing — development only","","| "+" | ".join(cols)+" |","|"+"---|"*len(cols)]
    for rec in view.to_dict("records"):
        lines.append("| "+" | ".join(f"{v:.4g}" if isinstance(v,float) else str(v) for v in rec.values())+" |")
    lines.extend(["","Baseline reference CPU-hours for2707 genes: "+str({k:round(v*2707/3600,2) for k,v in baseline.items()}),
        "","Each reuse/refit draw cost is measured in3 independent parametric draws per gene. Permutation draw cost is measured across actual BC draws. Analytic candidates use0 primary draws; their sequential fallback medians are unavailable unless actually profiled.",
        "","Both-scheme projections at100 draws and the precision cap are in smoke20.csv. They include a32-draw pilot for resampling. Using the observed median ignores signal-tail/censored cost and is not a production budget guarantee.",
        "","Software smoke is capped at1000 cells. Full-cell timings are required before production inference. Supplied baseline times are full-study references on different hardware. Learning and scheduler-allocation costs must be added separately."])
    (out/"smoke20.md").write_text("\n".join(lines)+"\n")
    print(view.to_string(index=False),flush=True)
if __name__=="__main__":report(full="--full" in sys.argv)
