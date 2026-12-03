"""Read-only evidence audit; --output writes the report after every validation passes."""
import argparse, collections, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def strict_rows(path,key,universe):
    raw=path.read_bytes();rows=[]
    if raw and not raw.endswith(b"\n"):raise ValueError(f"Unterminated row: {path}")
    for i,line in enumerate(raw.splitlines(),1):
        try:r=json.loads(line,parse_constant=lambda v: (_ for _ in ()).throw(ValueError(v)))
        except Exception as e:raise ValueError(f"{path}:{i}: {e}") from e
        if not isinstance(r,dict) or r.get(key) not in universe:raise ValueError(f"Foreign/missing ID {path}:{i}")
        if r.get("pvalue") is not None and not 0<=r["pvalue"]<=1:raise ValueError(f"Invalid pvalue {path}:{i}")
        rows.append(r)
    if len({r[key] for r in rows})!=len(rows):raise ValueError(f"Duplicate rows: {path}")
    return rows,dict(path=str(path.relative_to(ROOT)),rows=len(rows),sha256=sha(path),
                     terminated=True,duplicates=0,parse_errors=0,statuses=dict(collections.Counter(r["status"] for r in rows)))
def audit():
    report=dict(jsonl=[],inputs={},r_baselines={})
    main=ROOT/"data/processed/cuomo/benchmark_day0_day3"
    genes=pd.read_csv(main/"genes.tsv",sep="\t");cells=pd.read_csv(main/"cells.tsv",sep="\t")
    counts=np.load(main/"counts.npz");a,n=counts["A"],counts["D"]
    assert a.shape==n.shape==(len(genes),len(cells)) and np.all((a>=0)&(a<=n))
    assert sha(main/"counts.npz")==json.loads((main/"manifest.json").read_text())["counts_sha256"]
    universe=set(genes.gene_id);ix={g:i for i,g in enumerate(genes.gene_id)}
    for method in ("scdali","novel"):
        p=ROOT/f"benchmarks/results/cuomo_day0_day3/all/{method}.jsonl"
        rows,info=strict_rows(p,"gene_id",universe)
        for r in rows:
            keep=n[ix[r["gene_id"]]]>0
            assert r["ncell"]==int(keep.sum()) and r["ndonor"]==cells.loc[keep,"donor"].nunique()
        report["jsonl"].append(info)
    frozen=ROOT/"simulations/results/v2_calibration_stable"
    manifest=json.loads((frozen/"design.json").read_text())
    for key,path in [("model_sha256","methods/novel/v2/model.py"),("likelihood_sha256","methods/novel/v1/model.py"),("fast_implementation_sha256","methods/novel/v2/fast.py"),("protocol_sha256","benchmarks/CUOMO_PROTOCOL.md")]:
        assert sha(ROOT/path)==manifest[key],path
    for coverage in (3,10,30):
        dest=frozen/f"coverage_{coverage}"
        if not dest.exists():continue
        features=pd.read_csv(dest/"features.tsv",sep="\t")
        z=np.load(dest/"counts.npz");assert z["A"].shape==z["D"].shape==(2600,500)
        assert np.all((z["A"]>=0)&(z["A"]<=z["D"]))
        if not (dest/"novel.jsonl").exists():continue
        rows,info=strict_rows(dest/"novel.jsonl","feature_id",set(features.feature_id))
        truth=features.set_index("feature_id")
        for r in rows:
            for field in ("family","effect","seed","coverage"):assert r[field]==truth.loc[r["feature_id"],field]
        null=[r for r in rows if r["effect"]==0];N=len(null)
        k=sum(r["pvalue"] is not None and r["pvalue"]<.05 for r in null);fail=sum(r["pvalue"] is None for r in null)
        zcrit=norm.ppf(.975)
        def wilson(k):
            center=(k/N+zcrit*zcrit/(2*N))/(1+zcrit*zcrit/N)
            width=zcrit*np.sqrt(k/N*(1-k/N)/N+zcrit*zcrit/(4*N*N))/(1+zcrit*zcrit/N)
            return [float(center-width),float(center+width)]
        info.update(null_n=N,null_rejections=k,null_missing=fail,wilson=wilson(k),worst_case_wilson=wilson(k+fail),
                    complete=len(rows)==2600,calibration_gate=(wilson(k+fail)[1]<=.065 if len(rows)==2600 else None))
        report["jsonl"].append(info)
    for method in ("airpart","daesc_bb","daesc_mix"):
        p=ROOT/f"benchmarks/results/cuomo_day0_day3/all/{method}_feature_cache"
        report["r_baselines"][method]=dict(cache_files=len(list(p.glob("*.rds"))),lost_in_memory_results=True,
            restart_seed="20261030 + original one-based gene index; deviation from lost original run")
    p=ROOT/"data/processed/cuomo"
    import h5py
    m=pd.read_csv(p/"cells.tsv",sep="\t");u=pd.read_csv(p/"umap.tsv",sep="\t");x=np.load(p/"expression_pca.npz")
    expr=json.loads((p/"expression_processing.json").read_text())
    assert x["X_pca"].shape==(len(m),30) and np.isfinite(x["X_pca"]).all()
    assert u.cell_id.tolist()==m.cell_name.tolist() and np.isfinite(u[["UMAP1","UMAP2"]]).all().all()
    with h5py.File(p/"expression_selected.h5","r") as h:
        assert len(h)==expr["selected_genes_stored"]
        for key in h:
            arr=h[key][:]
            assert arr.shape==(len(m),) and np.isfinite(arr).all()
    report["inputs"]["expression"]=dict(complete=True,summary=expr)
    sensitivity=[]
    for record in json.loads((p/"sensitivity/summary.json").read_text()):
        d=p/"sensitivity"/record["label"];z=np.load(d/"counts.npz");gg=pd.read_csv(d/"genes.tsv",sep="\t");mm=pd.read_csv(d/"cells.tsv",sep="\t");v=pd.read_csv(d/"universe_audit.tsv",sep="\t");full=np.load(d/"all_counts.npz")
        assert sha(d/"counts.npz")==record["counts_sha256"]
        assert z["A"].shape==z["D"].shape==(len(gg),len(mm))
        assert np.all((z["A"]>=0)&(z["A"]<=z["D"]))
        assert gg.gene_id.tolist()==v.loc[v.eligible,"gene_id"].tolist()
        for key in ("A","D"):assert np.array_equal(full[key][v.eligible],z[key])
        sensitivity.append(record)
    report["inputs"]["sensitivity"]=dict(complete=True,summary=sensitivity)
    assert sha(ROOT/"README.md")=="6f018ddec7af0f6e5fea6bae2f9ae96727e811083a125dc52674df71cfdb62bf"
    report["readme_unchanged"]=True
    return report
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("--output");args=parser.parse_args()
    report=audit();serialized=json.dumps(report,indent=2)+"\n"
    if args.output:Path(args.output).write_text(serialized)
    print(serialized,flush=True)
