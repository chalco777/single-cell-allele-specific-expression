"""Summarize actual development output with explicit failure/precision limitations."""
import argparse
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR",str(ROOT/".mplconfig"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import beta
from statsmodels.stats.proportion import proportion_confint

COLORS=["#0072B2","#D55E00","#009E73","#CC79A7"]
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42,"figure.constrained_layout.use":True})


def save(fig,name):
    target=ROOT/"figures"/name
    fig.savefig(target.with_suffix(".pdf"),bbox_inches="tight")
    fig.savefig(target.with_suffix(".png"),dpi=300,bbox_inches="tight")
    plt.close(fig)


def schematic():
    fig,ax=plt.subplots(figsize=(11,3.8)); ax.axis("off")
    cells=[
        ["scDALI","BB","Cell-state kernel","Adjust via X","Preprocessing","No separate mass"],
        ["airpart","Binomial / BB","Partitions; EB","Adjust via formula","Preprocessing","No separate mass"],
        ["DAESC","BB","Design covariates","Donor random effect","Latent donor switch","No separate mass"],
        ["v1 prototype","BB + endpoints","Design / fixed graph","Donor integral","External soft phase","Capture-linked mass"],
    ]
    table=ax.table(cellText=cells,colLabels=["Method","Counts","Contexts","Donors","Orientation","Monoallelic endpoints"],
                   cellLoc="center",loc="center",colWidths=[.12,.14,.19,.18,.18,.19])
    table.auto_set_font_size(False); table.set_fontsize(9); table.scale(1,2.4)
    for (row,col),cell in table.get_celld().items():
        cell.set_edgecolor("white")
        cell.set_facecolor("#DDEBF4" if row==0 else "#E3F0E9" if row==4 else "#F2F2F2")
    ax.set_title("ASE model components: candidate design, no performance comparison",pad=22)
    ax.text(.5,.02,"v1 uses fixed bias/ambient anchors; equal-information ablation is required. n = 0 experimental datasets.",ha="center",transform=ax.transAxes,fontsize=9)
    save(fig,"fig_method_schematic_v1")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",nargs="?",default="simulations/results/v1_development")
    args=parser.parse_args(); directory=ROOT/args.directory
    d=pd.read_csv(directory/"features.csv")
    d["valid"]=d.pvalue.notna()
    groups=[]
    for keys,g in d.groupby(["generator","coverage","effect"],sort=True):
        n=len(g); failed=int((~g.valid).sum()); rejects=int((g.pvalue<=.05).sum())
        low=proportion_confint(rejects,n,method="wilson")[0]
        high=proportion_confint(rejects+failed,n,method="wilson")[1]
        groups.append(dict(generator=keys[0],coverage=int(keys[1]),effect=keys[2],attempted=n,valid=n-failed,failed=failed,
                           rejected_at_point05=rejects,rejection_rate_lower=rejects/n,rejection_rate_upper=(rejects+failed)/n,
                           wilson_lower_including_failure_uncertainty=float(low),wilson_upper_including_failure_uncertainty=float(high),
                           effect_rmse=float(np.sqrt(np.mean((g.beta_context-g.effect)**2))),
                           median_seconds=float(g.seconds.median()),max_worker_peak_rss_mib=float(g.worker_peak_rss_mib.max())))
    summary=pd.DataFrame(groups); summary.to_csv(directory/"summary.csv",index=False)
    valid=d[d.valid].copy()
    null=valid[valid.effect==0]
    schematic()
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    for j,(generator,g) in enumerate(null.groupby("generator")):
        p=np.sort(g.pvalue.to_numpy()); n=len(p); expected=(np.arange(n)+.5)/n
        axes[0].scatter(-np.log10(expected),-np.log10(p),label=f"{generator}, valid n={n}",color=COLORS[j],s=25)
    limit=max(2.,float(-np.log10(null.pvalue.min()))) if len(null) else 2.
    axes[0].plot([0,limit],[0,limit],color=".5",ls="--",lw=1)
    axes[0].set(xlabel="Expected −log10(p), uniform reference",ylabel="Observed −log10(p)",title="Null QQ: discrete B=39 bootstrap")
    axes[0].legend(fontsize=8)
    g=summary[summary.effect==0].reset_index(drop=True)
    x=np.arange(len(g)); middle=(g.rejection_rate_lower+g.rejection_rate_upper)/2
    axes[1].errorbar(x,middle,yerr=[middle-g.wilson_lower_including_failure_uncertainty,g.wilson_upper_including_failure_uncertainty-middle],fmt="o",color=COLORS[0],capsize=4)
    axes[1].axhline(.05,color=".4",ls="--")
    axes[1].set_xticks(x,[f"{r.generator}\ncov {r.coverage}\nn={r.attempted}, failed={r.failed}" for r in g.itertuples()],fontsize=8)
    axes[1].set(ylabel="Rejection fraction at nominal .05",ylim=(-.02,1.02),title="Small-n diagnostic; failure-aware 95% bounds")
    fig.suptitle("Exploratory only: insufficient null trials to establish calibration")
    save(fig,"fig_simulation_null_v1_development")

    fig,axes=plt.subplots(1,2,figsize=(10,4))
    g=summary[(summary.effect>0)&(summary.generator=="endpoint")].sort_values("coverage")
    middle=(g.rejection_rate_lower+g.rejection_rate_upper)/2
    axes[0].errorbar(g.coverage,middle,yerr=[middle-g.wilson_lower_including_failure_uncertainty,g.wilson_upper_including_failure_uncertainty-middle],fmt="o-",color=COLORS[0],capsize=4)
    axes[0].set(xlabel="Generating mean informative coverage",ylabel="Rejection fraction at nominal .05",ylim=(-.02,1.02),title="Effect = .8; eight attempted features per point")
    for j,(generator,g) in enumerate(d.groupby("generator")):
        axes[1].scatter(g.coverage,g.seconds,color=COLORS[j],label=f"{generator}, n={len(g)}",alpha=.6,s=20)
    axes[1].set(xlabel="Generating coverage setting",ylabel="Elapsed seconds per feature, including bootstrap",title="20 donors × 25 cells; B=39, two starts")
    axes[1].legend(fontsize=8)
    fig.suptitle("Development sensitivity and runtime; no baseline performance measured")
    save(fig,"fig_simulation_power_runtime_v1_development")

    truth=(valid.effect>0).to_numpy(); scores=-np.log10(valid.pvalue.to_numpy())
    fpr,tpr,prec,rec=[[] for _ in range(4)]
    for threshold in np.r_[np.inf,np.sort(np.unique(scores))[::-1]]:
        pred=scores>=threshold; tp=int((pred&truth).sum()); fp=int((pred&~truth).sum())
        tpr.append(tp/truth.sum()); fpr.append(fp/(~truth).sum())
        prec.append(tp/max(tp+fp,1) if tp+fp else 1.); rec.append(tp/truth.sum())
    auc=float(np.trapezoid(tpr,fpr)); ap=float(np.sum(np.diff(rec)*np.array(prec)[1:]))
    fig,axes=plt.subplots(1,2,figsize=(9,4))
    axes[0].plot(fpr,tpr,color=COLORS[0],marker="o",label=f"Complete-case AUC={auc:.2f}")
    axes[0].plot([0,1],[0,1],ls="--",color=".6")
    axes[0].set(xlabel="False-positive fraction",ylabel="True-positive fraction",title="Synthetic mean-effect ROC")
    axes[0].legend(fontsize=8)
    axes[1].step(rec,prec,where="post",color=COLORS[0],label=f"Complete-case AP={ap:.2f}")
    axes[1].axhline(float(truth.mean()),ls="--",color=".6")
    axes[1].set(xlabel="Recall",ylabel="Precision",title="Synthetic mean-effect precision–recall")
    axes[1].legend(fontsize=8)
    fig.suptitle(f"Descriptive development curves: {len(valid)} valid / {len(d)} attempted; failures excluded here only")
    save(fig,"fig_simulation_roc_pr_v1_development")

    fig,axes=plt.subplots(1,3,figsize=(11,3.6))
    for ax,column,label in zip(axes,["concentration","donor_sd","dropout_slope"],["BB concentration κ","Donor SD σ","Capture endpoint slope d1"]):
        ax.hist(d[column],bins=15,color=COLORS[0],edgecolor="white")
        ax.set(xlabel=label,ylabel="Attempted feature fits")
    fig.suptitle(f"Exploratory parameter estimates, n={len(d)} fits including invalid tests; boundary fits retained")
    save(fig,"fig_parameter_estimates_v1_development")

    metrics={"attempted":len(d),"valid_pvalues":len(valid),"invalid_tests":int((~d.valid).sum()),
             "bootstrap_draws":int(d.draws.iloc[0]),"minimum_pvalue":1/(int(d.draws.iloc[0])+1),
             "complete_case_roc_auc":auc,"complete_case_average_precision":ap,
             "interpretation":"Development only; failure exclusions affect ROC/PR; no FDR or superiority conclusion."}
    (directory/"metrics.json").write_text(json.dumps(metrics,indent=2)+"\n")
    print(json.dumps(metrics,indent=2))


if __name__=="__main__":
    main()
