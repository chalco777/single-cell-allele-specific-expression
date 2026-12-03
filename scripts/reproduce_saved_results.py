"""Recompute final human summaries and cross-check manuscript results."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/"figures/cuomo_20261105/source_tables"
CAL=ROOT/"figures/calibracion_20261108"
def main():
    out=ROOT/"results/recomputed";out.mkdir(parents=True,exist_ok=True)
    views=["full","training","heldout","reads_half","reads_quarter"]
    source=[SRC/("pseudotime_"+v+".parquet") for v in views]
    frames={v:pd.read_parquet(p) for v,p in zip(views,source)}
    expected=pd.read_csv(ROOT/"figures/cuomo_20261105/plotted_candidate_counts.csv")
    checks=[];tables=[];groups={}
    for view,frame in frames.items():
        assert not frame.duplicated(["method","gene_id"]).any()
        groups[view]={}
        for method,d in frame.groupby("method"):
            d=d.set_index("gene_id").sort_index()
            assert len(d)==2707
            p=np.where(d.usable_p,d.pvalue,1.)
            assert np.isfinite(p).all() and ((p>=0)&(p<=1)).all()
            q=false_discovery_control(p,method="bh")
            calls=(q<=.05)&d.usable_p.to_numpy()
            assert np.allclose(q,d.q_bh,atol=1e-12)
            assert np.array_equal(calls,d.candidate.to_numpy())
            d=d.copy();d["recomputed_candidate"]=calls;groups[view][method]=d
            tables.append(dict(view=view,method=method,genes=len(d),usable=int(d.usable_p.sum()),candidates=int(calls.sum())))
            checks.append(view+"/"+method+": BH and candidates")
    summary=pd.DataFrame(tables);summary.to_csv(out/"candidate_counts.csv",index=False)
    full=summary[summary.view.eq("full")].set_index("method")
    assert full.candidates.sort_index().equals(expected.set_index("method").candidate_count.sort_index().rename("candidates"))
    methods=expected.method.tolist();jaccard=[]
    for method in methods:
        left=groups["full"][method].recomputed_candidate
        for comparator in methods:
            right=groups["full"][comparator].recomputed_candidate
            union=int((left|right).sum());intersection=int((left&right).sum())
            jaccard.append(dict(method=method,comparator=comparator,intersection=intersection,union=union,
                jaccard=intersection/union if union else 1.))
    pd.DataFrame(jaccard).to_csv(out/"jaccard.csv",index=False)
    retention=[];replication=[]
    for method in methods:
        full_calls=groups["full"][method].recomputed_candidate
        for view in ("reads_half","reads_quarter"):
            tested=groups[view][method];hits=int((full_calls&tested.recomputed_candidate).sum());den=int(full_calls.sum())
            retention.append(dict(method=method,view=view,retained=hits,original_candidates=den,
                retention=hits/den if den else np.nan,usable=int(tested.usable_p.sum()),universe=2707))
        train=groups["training"][method];held=groups["heldout"][method]
        selected=train.recomputed_candidate&held.eligible&held.present&held.usable_p
        hits=int((false_discovery_control(held.loc[selected,"pvalue"].to_numpy(),method="bh")<=.05).sum()) if selected.any() else 0
        ntest=int(selected.sum());ntrain=int(train.recomputed_candidate.sum())
        replication.append(dict(method=method,training_candidates=ntrain,evaluable=ntest,replicated=hits,
            among_evaluable=hits/ntest if ntest else np.nan,of_training_list=hits/ntrain if ntrain else np.nan))
    retention=pd.DataFrame(retention);replication=pd.DataFrame(replication)
    expected_thin=pd.read_csv(ROOT/"figures/cuomo_20261105/plotted_thinning.csv")
    for row in retention.itertuples():
        e=expected_thin.query("method == @row.method and view == @row.view").iloc[0]
        assert row.retained==e.numerator and row.original_candidates==e.denominator
    expected_rep=pd.read_csv(ROOT/"figures/cuomo_20261105/plotted_replication.csv").set_index("method")
    for row in replication.itertuples():
        e=expected_rep.loc[row.method]
        assert row.replicated==e.numerator and row.evaluable==e.n_tested and row.training_candidates==e.denominator
    retention.to_csv(out/"read_depth.csv",index=False);replication.to_csv(out/"donor_replication.csv",index=False)
    power=pd.read_csv(CAL/"05_power_error_plotted.csv")
    assert len(power)==19 and (power.power.between(0,1)&power.fdr.between(0,1)).all()
    allfdr=pd.read_csv(CAL/"plotted_fdr.csv")
    assert len(allfdr)==19*54 and not allfdr.duplicated(["method","coverage","generator"]).any()
    mixed=allfdr[~allfdr.generator.isin(["variance_only","capture_confounded"])]
    for row in power.itertuples():
        assert np.isclose(mixed.loc[mixed.method.eq(row.method),"estimate"].mean(),row.fdr)
    ap=pd.read_csv(CAL/"06_average_precision.csv")
    assert len(ap)==57 and not ap.duplicated(["method","coverage"]).any()
    power.to_csv(out/"simulation_power_and_fdr.csv",index=False)
    ap.to_csv(out/"average_precision.csv",index=False)
    check=dict(status="pass",human_gene_method_views=len(summary),candidate_checks=len(checks),
        methods=len(methods),fixed_genes=2707,simulation_scenarios=54,matched_mixed_scenarios=48,
        checks=checks+["Jaccard recomputed","Read-depth numerators and denominators","Held-out selected-set BH",
            "Mixed FDR matches 48 scenario means","AP dimensions"],
        source_sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in source})
    (out/"validation.json").write_text(json.dumps(check,indent=2)+"\n")
    print("Verified 95 human method/view sets; 2707 genes each; overlap, thinning, replication and simulation FDR summaries.")
    print(power.loc[power.method.isin(["O","A","I","daesc_mix_spline"]),["method","power","fdr"]].to_string(index=False))
if __name__=="__main__":main()
