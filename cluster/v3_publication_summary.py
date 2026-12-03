"""Report saved v3 results. No model imports, fitting, simulation or figure rendering.

The registered gate is an annotation only. All rows/methods/scenarios are collected.
Large source collections are processed one scenario at a time; output tables are
CSV and Parquet, with a machine-readable schema and a figure-data catalog.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
import warnings

CODE_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(CODE_ROOT / ".envs/v3-report-libs"))
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import ndtri

MODELS = tuple("ABCDEFHIJMNO")
VARIANTS = ("airpart_day", "daesc_bb_linear", "daesc_bb_spline",
            "daesc_mix_linear", "daesc_mix_spline", "scdali_linear", "scdali_rbf")
METHODS = MODELS + VARIANTS
H_SCORE = "H_score_v1"
GENERATORS = ("DAESC_BB", "DAESC_Mix", "scDALI", "airpart") + MODELS + ("variance_only", "capture_confounded")
VIEWS = ("full", "training", "heldout", "reads_half", "reads_quarter")
ALPHAS = (.001, .005, .01, .025, .05, .1, .2)
LABEL = "post-hoc descriptive analysis; the registered gate stands"
SEED = 20261102
UNITS = {"seconds": "seconds; recorded elapsed fit time, not allocation CPU time",
         "coverage": "registered simulated mean coverage (3/10/30)",
         "truth_effect": "registered generator effect magnitude; not universally a regression coefficient",
         "effect": "method-specific saved scale; see effect_kind; not comparable across method families",
         "pvalue": "probability [0,1]; missing/invalid values retained",
         "q_bh": "BH adjusted p over frozen gene universe, invalid/missing assigned 1 for adjustment only",
         "q_by": "BY adjusted p over frozen gene universe, invalid/missing assigned 1 for adjustment only",
         "family": "independent simulated 13-feature family identifier, 0..199",
         "gene_id": "Ensembl gene ID for real data; registered family/feature ID for simulation",
         "threshold": "raw p-value rejection threshold; direction explicitly recorded",
         "analysis_label": "all results descriptive; gate unchanged",
         "diagnostics_json": "lossless saved diagnostics JSON, including native warnings when available",
         "provenance_json": "lossless source chunk provenance JSON",
         "source_path": "source path relative to project root",
         "source_sha256": "SHA256 of exact source bytes read",
         "alt_sum": "unphased ALT read-SNP counts, not parental allele counts or unique molecules",
         "total_sum": "total read-SNP counts, not unique molecules",
         "ci_low": "lower bound; confidence level/method specified in row or table documentation",
         "ci_high": "upper bound; confidence level/method specified in row or table documentation"}


def method_meta(method):
    if method in MODELS or method == H_SCORE:
        return "new", "new"
    if str(method).startswith("scdali"):
        return "existing", "scDALI"
    if str(method).startswith("airpart"):
        return "existing", "airpart"
    if str(method).startswith("daesc_bb"):
        return "existing", "DAESC-BB"
    if str(method).startswith("daesc_mix"):
        return "existing", "DAESC-Mix"
    return "not_applicable", "not_applicable"


def active_methods(ex):
    return tuple(H_SCORE if m == "H" and ex.hreg else m for m in METHODS)


def gate_annotation(ex, method):
    if method==H_SCORE:return ex.hgate.get("status","pending_or_unavailable")
    models=ex.gate.get("models",{})
    return models.get(method,"not_applicable") if isinstance(models,dict) else "unreadable_gate_annotation"


H_SHARED = "simulations/results/v3_H_score/shared_counts"


def h_strata():
    """Comparable fresh-H factor grid only (registered indices 0-53: continuous, 20 donors).

    Binary/donor-stress strata 54-131 were cancelled/deleted by user decision as not comparable
    with the other models; no model or simulation imports."""
    grid = [(c,g,"continuous",20) for c in (3,10,30) for g in GENERATORS]
    return [dict(stratum_index=i,coverage=c,generator=g,design=d,donors=n) for i,(c,g,d,n) in enumerate(grid)]


def reporting_seed(*parts):
    return int.from_bytes(hashlib.sha256("|".join(map(str,parts)).encode()).digest()[:8],"little") % (2**32-1)


def clean_json(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, default=str)


def number(value):
    try:
        v = float(value)
        return v if np.isfinite(v) else np.nan
    except (ValueError, TypeError):
        return np.nan


def saved_text(value):
    if value is None or (isinstance(value,(float,np.floating)) and not np.isfinite(value)):
        return ""
    return str(value)


def adjust(p, by=False):
    """Frozen denominator; missing/invalid p assigned 1 solely for multiplicity."""
    p = np.asarray(p, float)
    p = np.where(np.isfinite(p) & (p >= 0) & (p <= 1), p, 1.)
    if not len(p):
        return p
    order = np.argsort(p, kind="stable")
    factor = np.sum(1 / np.arange(1, len(p) + 1)) if by else 1.
    q = np.minimum.accumulate((p[order] * len(p) * factor / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty(len(p)); out[order] = np.minimum(q, 1.)
    return out


def wilson(k, n):
    if not n:
        return np.nan, np.nan
    z = stats.norm.ppf(.975); r = k / n; d = 1 + z*z/n
    c = (r + z*z/(2*n))/d; h = z*np.sqrt(r*(1-r)/n+z*z/(4*n*n))/d
    return max(0., c-h), min(1., c+h)


def bootstrap_mean(x, reps=2000, seed=SEED):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if not len(x):
        return np.nan, np.nan, np.nan
    draws = np.random.default_rng(seed).choice(x, (reps, len(x)), replace=True).mean(axis=1)
    return float(x.mean()), float(np.quantile(draws, .025)), float(np.quantile(draws, .975))


def cluster_mean_ci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2:
        return (float(x.mean()) if len(x) else np.nan), np.nan, np.nan, np.nan
    m = x.mean(); se = x.std(ddof=1)/np.sqrt(len(x)); h = stats.t.ppf(.975, len(x)-1)*se
    return float(m), float(max(0, m-h)), float(min(1, m+h)), float(se)


def corr(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    keep = np.isfinite(x) & np.isfinite(y); x=x[keep]; y=y[keep]
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return np.nan, int(len(x))
    return float(stats.spearmanr(x, y).statistic), int(len(x))


def correlation_ci(r, n):
    # Approximate descriptive Fisher interval for Spearman; no biological independence claim.
    if not np.isfinite(r) or n <= 3:
        return np.nan, np.nan
    z = np.arctanh(np.clip(r, -.999999999, .999999999)); h=1.96/np.sqrt(n-3)
    return float(np.tanh(z-h)), float(np.tanh(z+h))


def empirical_cutoff(p, alpha=.05):
    """Largest strict p<t threshold with empirical rejection fraction <= alpha.

    Strict inequality keeps ties conservative, including mass at p=1 and p=0.
    Invalid nulls are p=1 and remain in the calibration denominator.
    """
    p = np.sort(np.asarray(p, float))
    if not len(p):
        return np.nan
    k = min(int(np.floor(alpha * len(p))), len(p)-1)
    return float(p[k])


class Exporter:
    def __init__(self, root, out, bootstrap=2000):
        self.root = Path(root).absolute(); self.out=Path(out).absolute()
        if self.out != self.root/"benchmarks/results/v3_publication":
            # Test fixtures can choose their own root; production cannot overwrite other result trees.
            if self.root == CODE_ROOT:
                raise ValueError("Production output must be benchmarks/results/v3_publication")
        self.out.mkdir(parents=True, exist_ok=True)
        self.bootstrap=bootstrap; self.catalog=[]; self.inputs={}; self.issues=[]
        self.availability=[]; self.cal_records=[]; self.power_records=[]; self.family_parts=[]
        self.real_frames=[]; self.started=time.time()
        self.reg=self.optional_json("logs/v3/pipeline.json")
        self.jo=self.optional_json("logs/v3/jo_fast.json")
        self.gate=self.optional_json("simulations/results/v3_calibration/confirmation/gate.json")
        self.hreg=self.optional_json("logs/v3/h_score_revision.json")
        self.hgate=self.optional_json("simulations/results/v3_H_score/confirmation/gate.json")
        self.hshared=self.optional_json("logs/v3/h_score_shared_counts.json")
        self.h_summary=[];self.native_orphans=[]

    def optional_json(self, rel):
        p=self.root/rel
        if not p.exists(): return {}
        try:
            obj=json.loads(self.read(p,"metadata"))
            if not isinstance(obj,dict):raise ValueError("Expected JSON metadata object")
            return obj
        except Exception as exc:
            self.issues.append(dict(source_path=rel, issue="unreadable optional metadata", detail=str(exc)))
            return {}

    def read(self, path, category, rows=None):
        path=Path(path); data=path.read_bytes(); st=path.stat()
        rel=str(path.relative_to(self.root))
        self.inputs[rel]=dict(source_path=rel, category=category, bytes=len(data),
                              mtime_ns=st.st_mtime_ns, source_sha256=hashlib.sha256(data).hexdigest(),
                              rows=rows, stable_during_read=(path.stat().st_mtime_ns==st.st_mtime_ns))
        return data

    def table(self, name, rows, description, figures, provenance="saved result chunks"):
        df=rows.copy() if isinstance(rows,pd.DataFrame) else pd.DataFrame(rows)
        df.columns=df.columns.map(str)
        if "method" not in df: df["method"]="not_applicable"
        for col,i in (("method_class",0),("method_family",1)):
            if col not in df: df[col]=df["method"].map(lambda m:method_meta(m)[i])
        if "comparator" in df:
            df["comparator_class"]=df.comparator.map(lambda m:method_meta(m)[0])
            df["comparator_family"]=df.comparator.map(lambda m:method_meta(m)[1])
        if "method_active" not in df:
            df["method_active"]=df.method.map(lambda m: False if m=="H" and self.hreg else m in active_methods(self))
        if "method_version" not in df:
            df["method_version"]=df.method.map(lambda m:self.hreg.get("revision",H_SCORE) if m==H_SCORE else
                "legacy_H_superseded" if m=="H" and self.hreg else self.jo.get("revision","v3") if m in ("J","O") else "v3_or_native")
        if "simulation_namespace" not in df and name.startswith(("simulation/","calibration/","power/")):
            df["simulation_namespace"]="legacy_confirmation_seed20261102"
        df["analysis_label"]=LABEL
        p=self.out/name; p.parent.mkdir(parents=True,exist_ok=True)
        # No object-valued nested fields: all nested saved values are lossless JSON strings.
        for c in df:
            if df[c].dtype != object: continue
            if any(isinstance(x,(list,tuple,dict,np.ndarray)) for x in df[c].head(100)):
                df[c]=df[c].map(lambda x:clean_json(x) if isinstance(x,(list,tuple,dict,np.ndarray)) else x)
        for suffix,fn in ((".csv",lambda q:df.to_csv(q,index=False)),
                          (".parquet",lambda q:df.to_parquet(q,index=False,engine="pyarrow",compression="zstd"))):
            dest=p.with_suffix(suffix); tmp=dest.with_name(dest.name+".tmp")
            fn(tmp); os.replace(tmp,dest)
        self.catalog.append(dict(table=name,rows=len(df),description=description,figures=figures,
                                 provenance=provenance,columns=[dict(name=c,dtype=str(df[c].dtype),
                                 definition=column_definition(c),unit=column_unit(c)) for c in df.columns]))
        return df

    def normalize(self,row,method,prov,path,benchmark=None,view=None):
        d=row.get("diagnostics") or {}; null=d.get("null") or {};theta=null.get("theta") or []
        test=d.get("test") or {};orth=d.get("orthogonalization") or {};mc=test.get("monte_carlo_interval") or [np.nan,np.nan]
        eig=np.asarray(orth.get("nuisance_eigenvalues") or [],float)
        positive=eig[eig>0]
        pv=number(row.get("pvalue")); valid=bool(np.isfinite(pv) and 0<=pv<=1)
        status=str(row.get("status",row.get("note","unknown")))
        reason=saved_text(row.get("error")) or saved_text(d.get("error")) or saved_text(d.get("reason"))
        text=(status+" "+str(reason)).lower()
        if valid: failure="none"
        elif "clock" in text: failure="clock_unavailable"
        elif "eligib" in text or "absent in view" in text: failure="ineligible_or_absent_in_view"
        elif "timeout" in text or "180 seconds" in text: failure="observed_fit_timeout"
        elif "null" in text: failure="invalid_null"
        elif "integration" in text or "quadrature" in text: failure="integration_failure"
        elif "missing_result" in text: failure="missing_result"
        else: failure="numerical_or_native_failure"
        # Fast J/O retain base source/protocol AND separate fast revision pins.
        expected_source=self.reg.get("source")
        expected_protocol=self.reg.get("protocol")
        compatible=(not expected_source or not prov.get("source") or prov.get("source")==expected_source)
        compatible &= (not expected_protocol or not prov.get("protocol") or prov.get("protocol")==expected_protocol)
        if method in ("J","O") and self.jo and prov:
            compatible &= prov.get("fast_source")==self.jo.get("source") and prov.get("fast_protocol")==self.jo.get("protocol")
        if method==H_SCORE and self.hreg and prov:
            compatible &= prov.get("revision_hash")==self.hreg.get("revision_hash") and prov.get("base_source")==self.hreg.get("base_source")
        effect_kind=("null_score_projection_not_beta" if method in MODELS and method not in ("A","E","H","M","J","O")
                     else "not_saved" if method in MODELS or method==H_SCORE else "native_beta_if_saved")
        out=dict(method=method,gene_id=str(row.get("gene_id","")),pvalue=pv,valid_p=valid,
                 usable_p=valid and compatible, effect=number(row.get("effect",row.get("beta"))),
                 effect_kind=effect_kind,status=status,failure_type=failure,error=str(reason),
                 warnings=saved_text(row.get("warnings","")),seconds=number(row.get("seconds")),
                 ncell=number(row.get("ncell")),ndonor=number(row.get("ndonor")),
                 source_path=str(path.relative_to(self.root)),source_hash=prov.get("source",prov.get("base_source","legacy_unpinned")),
                 protocol_hash=prov.get("protocol","legacy_unpinned"),provenance_compatible=bool(compatible),
                 revision=prov.get("revision",prov.get("fast_revision","v3")),revision_hash=prov.get("revision_hash",""),fast_source_hash=prov.get("fast_source",""),fast_protocol_hash=prov.get("fast_protocol",""),
                 diagnostics_json=clean_json(d),provenance_json=clean_json(prov),saved_row_json=clean_json(row),
                 route=d.get("route","native" if method not in MODELS and method!=H_SCORE else "unknown"),
                 resampling=d.get("resampling",""),resamples=number(d.get("resamples",test.get("draws"))),
                 pilot_resamples=number(d.get("pilot_resamples")),p_floor=number(d.get("p_floor",test.get("p_floor"))),
                 maximum_resamples=number(d.get("maximum_resamples",prov.get("maximum"))),
                 exceedances=number(d.get("exceedances",test.get("exceedances"))),stopping=d.get("stopping","fixed_B" if method==H_SCORE else ""),
                 mc_tail_low=number(mc[0]),mc_tail_high=number(mc[1]),test_statistic=number(test.get("statistic")),
                 score_components=number(test.get("components")),dynamic_dispersion_loading=number(orth.get("dynamic_lambda")),
                 nuisance_condition_number=float(positive.max()/positive.min()) if len(positive) else np.nan,
                 active_nuisance_count=len(orth.get("active_nuisance") or []),state_basis_rank=number(orth.get("state_rank")),
                 active_nuisance_json=clean_json(orth.get("active_nuisance")),nuisance_eigenvalues_json=clean_json(orth.get("nuisance_eigenvalues")),
                 observed_null_reused=d.get("observed_null_reused",null.get("reused_observed_null")),bootstrap_null_refits=number(d.get("bootstrap_null_refits")),
                 null_seconds=number(d.get("null_seconds")),pilot_seconds=number(d.get("pilot_seconds")),
                 resample_seconds=number(d.get("resample_seconds")),analytic_seconds=number(d.get("analytic_seconds")),
                 null_gradient_max=number(null.get("gradient_max")),null_integration_error=number(null.get("integration_error")),
                 null_loglik=number(null.get("loglik")),null_success=null.get("success"),
                 null_intercept=number(theta[0]) if len(theta)>0 else np.nan,
                 null_log_kappa=number(theta[1]) if len(theta)>1 else np.nan,
                 null_log_donor_sd=number(theta[2]) if len(theta)>2 else np.nan,
                 null_theta_json=clean_json(null.get("theta")),peak_rss=number(row.get("peak_rss")),
                 rss_units=row.get("rss_units","not_recorded"),gate_status=gate_annotation(self,method))
        if benchmark is not None: out.update(benchmark=benchmark,view=view)
        for c in ("coverage","generator","family","truth_effect","design","donors"):
            if c in row: out[c]=row[c]
            elif c in prov: out[c]=prov[c]
        return out

    def chunks(self,folder,method,category,benchmark=None,view=None):
        records=[]; paths=sorted(folder.glob("chunk_*.json"))
        for p in paths:
            try:
                obj=json.loads(self.read(p,category)); rows=obj.get("rows",[]); prov=obj.get("provenance",{})
                self.inputs[str(p.relative_to(self.root))]["rows"]=len(rows)
                ids=[str(r.get("gene_id")) for r in rows]
                if len(ids)!=len(set(ids)) or (obj.get("gene_ids") is not None and ids!=list(map(str,obj["gene_ids"]))):
                    self.issues.append(dict(source_path=str(p.relative_to(self.root)),issue="chunk gene ID/order mismatch",detail="retained with provenance_compatible=false"))
                    prov=dict(prov,source="INVALID_GENE_ID_ORDER")
                records.extend(self.normalize(r,method,prov,p,benchmark,view) for r in rows)
            except Exception as exc:
                self.issues.append(dict(source_path=str(p.relative_to(self.root)),issue="unreadable chunk",detail=str(exc)))
        # Recover only terminal per-gene outcomes when a task ended before committing
        # its enclosing chunk. Never read partial_ Monte Carlo state as a p-value.
        recovered=0;expected=2600 if category in ("simulation","H_score_simulation") else 2707
        if len(records)<expected:
            seen={r["gene_id"] for r in records}
            for pattern in ("gene_*.json","row_*.json"):
                for p in sorted(folder.glob(pattern)):
                    prefix="gene_" if pattern.startswith("gene") else "row_"
                    gid=p.stem[len(prefix):]
                    if gid in seen:continue
                    try:
                        obj=json.loads(self.read(p,category+"_terminal_checkpoint"));row=obj.get("row")
                        if not isinstance(row,dict) or "gene_id" not in row or "status" not in row:continue
                        r=self.normalize(row,method,obj.get("provenance",{}),p,benchmark,view)
                        r["terminal_checkpoint_recovered"]=True;records.append(r);seen.add(r["gene_id"]);recovered+=1
                    except Exception as exc:
                        self.issues.append(dict(source_path=str(p.relative_to(self.root)),issue="unreadable terminal checkpoint",detail=str(exc)))
        self.availability.append(dict(method=method,category=category,benchmark=benchmark,view=view,
                                      source_path=str(folder.relative_to(self.root)),chunks_found=len(paths),rows_found=len(records),terminal_checkpoints_recovered=recovered))
        return records


def column_unit(c):
    if c in UNITS: return UNITS[c]
    if "seconds" in c: return "seconds"
    if "hours" in c: return "hours; sum recorded elapsed fit durations unless labeled allocation"
    if c.startswith(("n_","count","attempted","valid","invalid","candidates","families","nulls")) or c.endswith(("_count","_genes","_rows")): return "count"
    if c.startswith(("p_","q_")) or any(s in c for s in ("rate","power","fdr","fwer","retention","precision","recall","tpr","fpr","jaccard","auc")): return "dimensionless; definition in table description"
    return "identifier/category or dimensionless saved statistic; see definition"


def column_definition(c):
    if c in UNITS: return UNITS[c]
    explicit={"method":"canonical method variant ID; all 12 new and seven existing variants retained",
              "method_class":"new/existing/not_applicable", "method_family":"new/scDALI/airpart/DAESC-BB/DAESC-Mix",
              "benchmark":"pseudotime (primary) or day0_day3 (secondary); distinct hypotheses",
              "view":"full/training/heldout/reads_half/reads_quarter",
              "valid_p":"finite numeric p in [0,1], irrespective of gate or optimizer warning",
              "usable_p":"valid_p and compatible frozen provenance/truth",
              "provenance_compatible":"source/protocol/IDs match registered active revision where pinned",
              "gate_status":"saved gate annotation only; never filters collection or descriptive analysis",
              "failure_type":"explicit missingness category; valid native warning outputs retained",
              "effect_kind":"scale of saved effect; new null score projection is not an alternative regression slope",
              "subset":"all/existing_and_stress/new_generators/leave_own_generator_out",
              "aggregation":"scenario/coverage/generator/subset; pooled family means equally weighted",
              "invalid_policy":"explicit failure handling for this performance measure",
              "ci_method":"confidence interval construction; pointwise unless simultaneous indicated",
              "ci_level":"nominal confidence level; simultaneous family specified separately",
              "expected":"registered denominator, independent of actual completion",
              "complete":"required outcome count and identities present; not statistical validation",
              "candidate":"descriptive q threshold only; not a validated discovery",
              "present":"saved outcome exists; absent placeholders are not fitted outcomes",
              "scenario":"coverage and generator combination",
              "scope":"scope of metric or inventory; see associated dimensions",
              "definition":"human-readable precise metric or metadata definition"}
    explicit.update({"method_active":"active analysis version; superseded H remains collected with false",
        "method_version":"registered revision identity; never combine superseded and new H under one gate",
        "simulation_namespace":"count-generation seed/version namespace; equal IDs across namespaces do not imply matching data",
        "terminal_checkpoint_recovered":"terminal saved per-gene outcome recovered when its enclosing chunk was uncommitted; partial Monte Carlo states excluded",
        "mc_tail_low":"stored fixed-B95% Clopper-Pearson lower bound for conditional multiplier tail probability; not biological uncertainty",
        "mc_tail_high":"stored fixed-B95% Clopper-Pearson upper bound; no valid fixed-n interval invented for sequential BC tests",
        "q_bh_mc_lower":"BH adjustment of lower pointwise MC tail bounds, invalids=1; descriptive boundary sensitivity only",
        "q_bh_mc_upper":"BH adjustment of upper pointwise MC tail bounds; not simultaneous inference for the full candidate set",
        "dynamic_dispersion_loading":"saved H nuisance lambda multiplying the learned state-dependent log-precision profile",
        "bootstrap_null_refits":"recorded count of nuisance refits inside bootstrap; new H is zero",
        "donors":"registered number of donors for H simulation stratum; ndonor is realized informative count"})
    if c in explicit: return explicit[c]
    if c.endswith("_json"): return "JSON encoded saved metadata/diagnostics; no new fit"
    if c.endswith("_low") or c.endswith("_high"): return "confidence bound or quantile named in prefix; construction stated in ci_method/table"
    return c.replace("_"," ")+"; interpreted within the table's documented grouping and metric definition"


def roc_metrics(p, truth, family):
    """Exact tie-aware ROC/AP and delete-family jackknife uncertainty.

    Invalid p=1 remain in the unconditional version; caller exports valid-only
    separately. Families, not individual features, are the uncertainty unit.
    """
    p=np.asarray(p,float); truth=np.asarray(truth,bool); family=np.asarray(family)
    if not truth.any() or truth.all(): return [], []
    unique,inv=np.unique(p,return_inverse=True); fams,fi=np.unique(family,return_inverse=True)
    pos=np.zeros((len(fams),len(unique))); neg=np.zeros_like(pos)
    np.add.at(pos,(fi[truth],inv[truth]),1); np.add.at(neg,(fi[~truth],inv[~truth]),1)
    pp=pos.sum(axis=0); nn=neg.sum(axis=0)
    def calc(a,b):
        if a.sum()==0 or b.sum()==0: return (np.nan,)*3
        tp=np.r_[0,np.cumsum(a)]; fp=np.r_[0,np.cumsum(b)]
        tpr=tp/a.sum(); fpr=fp/b.sum(); precision=np.divide(tp,tp+fp,out=np.ones(len(tp)),where=(tp+fp)>0)
        auc=float(np.trapezoid(tpr,fpr)); below=fpr<.1
        # Include all vertical points at .1, then a boundary interpolated on the ROC polyline.
        j=np.searchsorted(fpr,.1,side="right"); xx=np.r_[fpr[:j],.1]; yy=np.r_[tpr[:j],np.interp(.1,fpr,tpr)]
        pauc=float(np.trapezoid(yy,xx)); ap=float(np.sum(np.diff(tpr)*precision[1:]))
        return auc,pauc,ap
    estimate=calc(pp,nn)
    jack=np.array([calc(pp-pos[i],nn-neg[i]) for i in range(len(fams))])
    metrics=[]
    for j,name in enumerate(("auc","pauc_fpr_0.1_raw","average_precision")):
        v=jack[:,j];v=v[np.isfinite(v)]
        se=float(np.sqrt((len(v)-1)/len(v)*np.sum((v-v.mean())**2))) if len(v)>1 else np.nan
        ceiling=.1 if j==1 else 1.
        metrics.append(dict(metric=name,estimate=estimate[j],ci_low=max(0,estimate[j]-1.96*se),
                            ci_high=min(ceiling,estimate[j]+1.96*se),mc_se=se,n_families=len(fams),
                            ci_method="delete-family jackknife normal, pointwise 95%",ci_level=.95))
    thresholds=np.unique(np.r_[-1.,0.,np.geomspace(1e-8,1,201),np.linspace(0,1,201),unique])
    idx=np.searchsorted(unique,thresholds,side="right")
    tp=np.r_[0,np.cumsum(pp)][idx];fp=np.r_[0,np.cumsum(nn)][idx]
    curves=[]
    for t,a,b in zip(thresholds,tp,fp):
        lo0,hi0=wilson(b,nn.sum());lo1,hi1=wilson(a,pp.sum())
        curves.append(dict(threshold=t,threshold_rule="p<=threshold",tp=int(a),fp=int(b),
                           n_alternative=int(pp.sum()),n_null=int(nn.sum()),tpr=a/pp.sum(),fpr=b/nn.sum(),
                           precision=a/(a+b) if a+b else 1.,recall=a/pp.sum(),
                           fpr_iid_reference_low=lo0,fpr_iid_reference_high=hi0,
                           tpr_iid_reference_low=lo1,tpr_iid_reference_high=hi1,
                           ci_method="Wilson iid reference only; family dependence not adjusted in point bands"))
    return curves,metrics


def simulation_report(ex):
    cal=ex.root/"simulations/results/v3_calibration/confirmation"
    family_meta=[]; pooled={}; pooled_present=[]; auc_rows=[]; qq_rows=[]; hist_rows=[];simcost=[];simfail=[]
    for coverage in (3,10,30):
      for generator in GENERATORS:
        scenario=f"coverage_{coverage}/{generator}"; print("REPORT simulation",scenario,flush=True)
        ids=[f"family_{f}_feature_{k}" for f in range(200) for k in range(13)]
        family=np.repeat(np.arange(200),13); within=np.tile(np.arange(13),200)
        truth=np.zeros(2600) if generator in ("variance_only","capture_confounded") else np.tile([0.]*10+[.25,.5,.8],200)
        null=truth==0; alt=~null
        ps=np.ones((2600,len(METHODS))); present=np.zeros_like(ps,dtype=bool); usable=np.zeros_like(present)
        scenario_raw=[]; scenario_families=[]; curve_rows=[]; threshold_rows=[]
        family_metric={}; fam_complete=np.zeros((200,len(METHODS)),bool)
        for mi,(raw,method) in enumerate(zip(METHODS,active_methods(ex))):
            if raw=="H" and ex.hreg:
                # Frozen H_score_v1 on the identical saved counts; legacy H is superseded and deleted.
                folder=ex.root/H_SHARED/f"coverage_{coverage}"/generator
            elif raw in MODELS:
                engine="analytic" if raw in ("A","E","H","M","J","O") else "sequential"
                folder=cal/"permutation"/engine/raw/f"coverage_{coverage}"/generator
            else: folder=cal/"baselines"/raw/f"coverage_{coverage}"/generator
            rows=ex.chunks(folder,method,"simulation")
            frame=pd.DataFrame(rows)
            if len(frame) and frame.gene_id.duplicated().any():
                raise ValueError(f"Duplicate simulation outcome {scenario}/{method}; cannot silently select one")
            byid={r["gene_id"]:r for r in rows}; unexpected=set(byid)-set(ids)
            if unexpected: ex.issues.append(dict(source_path=str(folder.relative_to(ex.root)),issue="unexpected simulation IDs",detail=clean_json(sorted(unexpected))))
            for i,gid in enumerate(ids):
                r=byid.get(gid)
                if r is None:
                    r=ex.normalize(dict(gene_id=gid,status="missing_result"),method,{},folder)
                    r["present"]=False
                else:
                    r["present"]=True; present[i,mi]=True
                    if r.get("family")!=int(family[i]) or number(r.get("truth_effect"))!=truth[i]:
                        r["provenance_compatible"]=False;r["usable_p"]=False
                        ex.issues.append(dict(source_path=r["source_path"],issue="truth/family mismatch",detail=gid))
                r.update(coverage=coverage,generator=generator,scenario=scenario,family=int(family[i]),truth_effect=float(truth[i]))
                usable[i,mi]=r["usable_p"]; ps[i,mi]=r["pvalue"] if r["usable_p"] else 1.
                scenario_raw.append(r)
            p=ps[:,mi]; valid=usable[:,mi]; pmat=p.reshape(200,13); tmat=truth.reshape(200,13)
            fam_complete[:,mi]=present[:,mi].reshape(200,13).all(axis=1)
            shared=dict(method=method,coverage=coverage,generator=generator,scenario=scenario,
                        expected_rows=2600,present_rows=int(present[:,mi].sum()),complete=bool(present[:,mi].all()),
                        n_families=200,gate_status=gate_annotation(ex,method))
            md=pd.DataFrame(scenario_raw[-2600:])
            for group,sel in (("all",np.ones(2600,bool)),("null",null),("alternative",alt)):
                timing=md.loc[sel,"seconds"].dropna()
                simcost.append(dict(**{k:shared[k] for k in ("method","coverage","generator","scenario")},truth_group=group,
                    n_rows=int(sel.sum()),n_valid=int(valid[sel].sum()),recorded_times=len(timing),
                    median_seconds=float(timing.median()) if len(timing) else np.nan,
                    q25_seconds=float(timing.quantile(.25)) if len(timing) else np.nan,
                    q75_seconds=float(timing.quantile(.75)) if len(timing) else np.nan,
                    p95_seconds=float(timing.quantile(.95)) if len(timing) else np.nan,
                    total_recorded_elapsed_hours=float(timing.sum()/3600)))
                lo,hi=wilson(int((~valid[sel]).sum()),int(sel.sum()))
                ex.cal_records.append(dict(**shared,alpha=np.nan,metric="invalid_rate",truth_group=group,
                    estimate=float((~valid[sel]).mean()) if sel.any() else np.nan,ci_low=lo,ci_high=hi,
                    numerator=int((~valid[sel]).sum()),denominator=int(sel.sum()),invalid_policy="includes missing and incompatible provenance; present flag distinguishes these",
                    ci_method="Wilson descriptive 95%",ci_level=.95))
            for (failure,status),sub in md.groupby(["failure_type","status"],dropna=False):
                simfail.append(dict(**{k:shared[k] for k in ("method","coverage","generator","scenario")},
                    failure_type=failure,status=status,count=len(sub),null_count=int(sub.truth_effect.eq(0).sum()),
                    alternative_count=int(sub.truth_effect.gt(0).sum()),denominator=2600))
            # Cross-fitted empirical size adjustment: whole families are held out together.
            cutoffs=np.zeros(2600); cutoff_all=empirical_cutoff(p[null])
            for fold in range(5):
                train=(family%5!=fold)&null; test=(family%5==fold)
                cut=empirical_cutoff(p[train]);cutoffs[test]=cut
                threshold_rows.append(dict(**shared,fold=fold,alpha=.05,threshold=cut,threshold_rule="p<threshold",
                    adjustment="five-fold family crossfit",n_calibration_null=int(train.sum()),
                    calibration_rejects=int(np.sum(p[train]<cut)),test_null=int(np.sum(test&null)),
                    test_null_rejects=int(np.sum((p<cut)&test&null))))
            adjusted=(p<cutoffs)&valid
            adjusted_in=(p<cutoff_all)&valid
            threshold_rows.append(dict(**shared,fold=-1,alpha=.05,threshold=cutoff_all,threshold_rule="p<threshold",
                    adjustment="in-sample descriptive",n_calibration_null=int(null.sum()),
                    calibration_rejects=int(np.sum((p<cutoff_all)&null)),test_null=int(null.sum()),
                    test_null_rejects=int(np.sum(adjusted_in&null))))
            for alpha in ALPHAS:
                qmat=np.stack([adjust(z) for z in pmat]); bh=qmat<=alpha
                rej=(p<alpha)&valid; worst=rej|~valid
                for policy,success,denom in (("invalid_as_rejection_gate",int(np.sum(worst&null)),int(null.sum())),
                                             ("invalid_excluded",int(np.sum(rej&null)),int(np.sum(valid&null))),
                                             ("invalid_as_nonrejection",int(np.sum(rej&null)),int(null.sum()))):
                    lo,hi=wilson(success,denom)
                    rate=success/denom if denom else np.nan
                    ex.cal_records.append(dict(**shared,alpha=alpha,metric="type_i",invalid_policy=policy,
                        estimate=rate,ci_low=lo,ci_high=hi,mc_se=math.sqrt(rate*(1-rate)/denom) if denom else np.nan,
                        ci_method="Wilson 95%; gate reference assumes binomial null experiments",ci_level=.95,
                        numerator=success,denominator=denom,invalid_null=int(np.sum(~valid&null))))
                fp=(bh&(tmat==0)).sum(axis=1); discoveries=bh.sum(axis=1)
                fdp=fp/np.maximum(discoveries,1); fwer=fp>0
                _,flo,fhi=bootstrap_mean(fdp,ex.bootstrap)
                invalid_null=int(np.sum(~valid&null)); wlo,whi=wilson(int(np.sum((rej|~valid)&null)),int(null.sum()))
                if alpha==.05:
                    family_metric["fdr",mi]=fdp
                    ex.cal_records.append(dict(**shared,alpha=alpha,metric="joint_gate_scenario",invalid_policy="typeI invalid=rejection; FDR invalid=p1",
                        estimate=float(whi<=.065 and fhi<=.065),ci_low=np.nan,ci_high=np.nan,
                        type_i_upper=whi,fdr_upper=fhi,invalid_null=invalid_null,
                        ci_method="registered Wilson upper and family-bootstrap FDR upper <=0.065",ci_level=.95))
                for metric,vals in (("fdr",fdp),("fwer",fwer.astype(float))):
                    est,lo,hi=bootstrap_mean(vals,ex.bootstrap)
                    ex.cal_records.append(dict(**shared,alpha=alpha,metric=metric,invalid_policy="invalid_as_nonrejection_BH_p1",
                        estimate=est,ci_low=lo,ci_high=hi,mc_se=float(np.std(vals,ddof=1)/np.sqrt(200)),
                        ci_method="independent-family percentile bootstrap 95%",ci_level=.95,numerator=float(vals.sum()),denominator=200))
                for f in range(200):
                    scenario_families.append(dict(**{k:shared[k] for k in ("method","coverage","generator","scenario")},family=f,alpha=alpha,
                        fdp=float(fdp[f]),false_positive=int(fp[f]),rejections=int(discoveries[f]),fwer=bool(fwer[f]),
                        n_null=int((tmat[f]==0).sum()),n_alternative=int((tmat[f]>0).sum()),
                        present_rows=int(present[:,mi].reshape(200,13)[f].sum()),valid_rows=int(valid.reshape(200,13)[f].sum())))
                if alt.any():
                    for effect in ("all",.25,.5,.8):
                        mask=alt if effect=="all" else truth==effect; mm=mask.reshape(200,13)
                        tests=[("nominal",rej),("family_bh",bh.ravel())]
                        if alpha==.05: tests += [("size_adjusted_crossfit",adjusted),("size_adjusted_insample",adjusted_in)]
                        for metric,hits in tests:
                            den=mm.sum(axis=1); vals=((hits&mask).reshape(200,13).sum(axis=1)/np.maximum(den,1))
                            est,lo,hi=bootstrap_mean(vals,ex.bootstrap)
                            ex.power_records.append(dict(**shared,alpha=alpha,effect_size=str(effect),metric=metric,
                                estimate=est,ci_low=lo,ci_high=hi,mc_se=float(vals.std(ddof=1)/np.sqrt(200)),
                                numerator=int(np.sum(hits&mask)),denominator=int(mask.sum()),
                                invalid_policy="invalid_as_nonrejection",ci_method="family percentile bootstrap 95%",ci_level=.95,
                                achieved_null_size=float(np.sum(hits&null)/null.sum())))
                            if alpha==.05: family_metric[metric,str(effect),mi]=vals
            for alpha in ALPHAS:
                fnull=np.sum(((p<alpha)&null).reshape(200,13),axis=1)/np.sum(null.reshape(200,13),axis=1)
                est,lo,hi,se=cluster_mean_ci(fnull)
                ex.cal_records.append(dict(**shared,alpha=alpha,metric="type_i_family_cluster",invalid_policy="invalid_as_nonrejection",
                    estimate=est,ci_low=lo,ci_high=hi,mc_se=se,ci_method="family-mean t interval 95%",ci_level=.95))
            nullp=p[null&valid]
            if len(nullp):
                for q in np.linspace(.001,.999,1001):
                    rank=max(1,min(len(nullp),int(np.ceil(q*len(nullp)))))
                    lo=stats.beta.ppf(.025,rank,len(nullp)+1-rank);hi=stats.beta.ppf(.975,rank,len(nullp)+1-rank)
                    qq_rows.append(dict(**{k:shared[k] for k in ("method","coverage","generator","scenario")},
                        quantile=q,observed_p=float(np.quantile(nullp,q)),expected_p=q,
                        uniform_order_reference_low=lo,uniform_order_reference_high=hi,n_valid_null=len(nullp),
                        ci_method="iid uniform order-statistic reference only; families may be dependent"))
                counts,edges=np.histogram(nullp,bins=np.linspace(0,1,21))
                for k,n in enumerate(counts):hist_rows.append(dict(**{k:shared[k] for k in ("method","coverage","generator","scenario")},
                    bin_left=edges[k],bin_right=edges[k+1],count=int(n),n_valid_null=len(nullp),invalid_null=int(np.sum(null&~valid))))
            if alt.any():
                for policy,keep in (("invalid_as_p1",np.ones(2600,bool)),("valid_only",valid)):
                    curves,metrics=roc_metrics(p[keep],alt[keep],family[keep])
                    curve_rows.extend(dict(**shared,invalid_policy=policy,**r) for r in curves)
                    auc_rows.extend({**shared,"invalid_policy":policy,**r} for r in metrics)
        ex.table(f"simulation/rows/coverage_{coverage}_{generator}",scenario_raw,
                 "All registered 2600 outcomes per method; absent rows explicitly padded. Full diagnostics retained. Truth comes from frozen protocol, verified against saved rows.",
                 "any future simulation figure, gene-paired scatter, failure and parameter diagnostics",scenario)
        ex.table(f"simulation/families/coverage_{coverage}_{generator}",scenario_families,
                 "BH within 13-feature family, seven q thresholds; family FDP/FWER and denominators. Invalid p=1 only in adjustment.",
                 "FDR distributions, operating curves, family bootstrap",scenario)
        ex.table(f"power/roc_pr/coverage_{coverage}_{generator}",curve_rows,
                 "Exact tie-aware ROC/PR point tables plus dense threshold grid. Two failure policies. IID Wilson bands are reference only, not family-adjusted inference.",
                 "ROC, PR, low-FPR zoom; all underlying rows also exported",scenario)
        ex.table(f"power/thresholds/coverage_{coverage}_{generator}",threshold_rows,
                 "Strict empirical size thresholds, five disjoint family folds and in-sample descriptive threshold. Crossfit fixes calibration size, heldout achieved size may differ.",
                 "size/power adjustment and threshold stability",scenario)
        if alt.any():
            family_meta.extend(dict(coverage=coverage,generator=generator,family=f) for f in range(200))
            pooled_present.append(fam_complete)
            for metric in ("nominal","family_bh","size_adjusted_crossfit","size_adjusted_insample"):
              for effect in ("all","0.25","0.5","0.8"):
                mat=np.column_stack([family_metric[metric,effect,j] for j in range(len(METHODS))])
                pooled.setdefault((metric,effect),[]).append(mat)
    ex.table("calibration/scenario_metrics",ex.cal_records,
             "Every method ×54 scenario ×alpha: Wilson type-I, family-cluster type-I, bootstrap FDR/FWER and unchanged joint gate criterion. No gate-based filtering.",
             "calibration heatmaps, type-I/FDR forest plots, alpha calibration curves")
    ex.table("calibration/null_qq",qq_rows,"1001 valid-null p quantiles per scenario and method; beta order bands are iid reference, not simultaneous or family-adjusted.","QQ panels, calibration tails")
    ex.table("calibration/null_histograms",hist_rows,"20 bins over valid null p, with invalid-null denominator retained.","histograms, p-value diagnostics")
    ex.table("power/scenario_metrics",ex.power_records,"Unconditional power by effect/alpha. BH within family; size adjustment is raw-p threshold at 5%, not BH-adjusted power.","effect-size power curves, coverage and mechanism facets")
    ex.table("power/auc",auc_rows,"Exact ROC AUC, unstandardized pAUC(FPR<=0.1), average precision. Delete-family jackknife 95% intervals; negative lower bounds clipped at zero.","AUC/pAUC/AP heatmaps and forest plots")
    ex.table("cost/simulation_summary",simcost,"Recorded elapsed per-fit cost by method/scenario/null-vs-alternative; excludes unrecorded training/retries. Not allocation CPU-hours.","runtime-versus-coverage/power and failure-cost panels")
    ex.table("reliability/simulation_failures",simfail,"All simulation failure/native status categories with null/alternative counts; valid p with warnings remain visible.","failure mechanism heatmaps and sensitivity to exclusion")
    paired_and_rankings(ex,pd.DataFrame(family_meta),{k:np.concatenate(v) for k,v in pooled.items()},np.concatenate(pooled_present))


def scenario_subsets(method):
    own={"airpart_day":"airpart","daesc_bb_linear":"DAESC_BB","daesc_bb_spline":"DAESC_BB",
         "daesc_mix_linear":"DAESC_Mix","daesc_mix_spline":"DAESC_Mix","scdali_linear":"scDALI","scdali_rbf":"scDALI",H_SCORE:"H"}.get(method,method)
    return {"all":set(GENERATORS),"existing_and_stress":set(GENERATORS[:4]+GENERATORS[-2:]),
            "new_generators":set(MODELS),"leave_own_generator_out":set(GENERATORS)-{own}}


def paired_and_rankings(ex,meta,matrices,present):
    ranking=[]; cal=pd.DataFrame(ex.cal_records); passes=cal[cal.metric=="joint_gate_scenario"]
    labels=active_methods(ex)  # H slot is H_score_v1 on identical counts when the revision exists
    for method in labels:
      for subset,gens in scenario_subsets(method).items():
       for cov in ("all",3,10,30):
        s=passes[(passes.method==method)&passes.generator.isin(gens)]
        if cov!="all":s=s[s.coverage==cov]
        ranking.append(dict(method=method,subset=subset,coverage=str(cov),scenarios_passed=int(s.estimate.sum()),
                            scenarios_evaluated=len(s),scenarios_expected=len(gens)*(3 if cov=="all" else 1),
                            mean_pass_fraction=float(s.estimate.mean()) if len(s) else np.nan))
    ex.table("calibration/rankings",ranking,"Per-method scenario subsets, including own-generator exclusion. Failed/missing scenarios not promoted. This is not a potency ranking.","robustness rankings, subset sensitivity panels")
    groups=[("subset",s,"all",g) for s,g in scenario_subsets("A").items() if s!="leave_own_generator_out"]
    groups += [("coverage","all",str(c),set(GENERATORS)) for c in (3,10,30)]
    groups += [("generator",g,"all",{g}) for g in GENERATORS if g not in GENERATORS[-2:]]
    groups += [("scenario",g,str(c),{g}) for c in (3,10,30) for g in GENERATORS if g not in GENERATORS[-2:]]
    pairs=[]; agg=[]; family_export=[]
    for (metric,effect),x in matrices.items():
        for j,m in enumerate(labels):
            z=meta.copy();z["method"]=m;z["metric"]=metric;z["effect_size"]=effect
            z["family_power"]=x[:,j];z["complete_family"]=present[:,j];family_export.append(z)
        # One bootstrap matrix for all methods per group (shared pairings, bounded memory).
        cache={}
        for aggregation,subset,cov,gens in groups+[("subset","leave_own_generator_out","all",set())]:
            for mi,method in enumerate(labels[:len(MODELS)]):
                active=scenario_subsets(method)["leave_own_generator_out"] if subset=="leave_own_generator_out" else gens
                keep=meta.generator.isin(active).to_numpy().copy()
                if cov!="all": keep &= meta.coverage.eq(int(cov)).to_numpy()
                # Missing computational families are excluded jointly for all 19 methods;
                # numerical failures are present outcomes and remain non-discoveries.
                keep &= present.all(axis=1)
                idx=np.flatnonzero(keep)
                if not len(idx):continue
                key=(tuple(sorted(active)),cov)
                if key not in cache:
                    xx=x[idx];obs=xx.mean(axis=0);rng=np.random.default_rng(SEED)
                    boot=np.zeros((ex.bootstrap,len(METHODS)))
                    strata=meta.iloc[idx].groupby(["coverage","generator"],sort=True).indices.values()
                    for ids in strata:
                        # Multinomial frequencies equal ordinary within-stratum resampling.
                        w=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=ex.bootstrap)
                        boot += w@xx[np.asarray(ids)]
                    boot/=len(xx);cache[key]=(obs,boot)
                obs,boot=cache[key]
                for comp in VARIANTS+("A",):
                    bi=METHODS.index(comp);delta=boot[:,mi]-boot[:,bi]
                    multiplicity=12 if comp=="A" else 12*7
                    pairs.append(dict(method=method,comparator=comp,aggregation=aggregation,subset=subset,coverage=cov,
                        metric=metric,effect_size=effect,n_families=len(idx),estimate=float(obs[mi]-obs[bi]),
                        method_power=float(obs[mi]),comparator_power=float(obs[bi]),
                        ci_low=float(np.quantile(delta,.025)),ci_high=float(np.quantile(delta,.975)),
                        simultaneous_low=float(np.quantile(delta,.025/multiplicity)),simultaneous_high=float(np.quantile(delta,1-.025/multiplicity)),
                        ci_method=f"stratified paired family bootstrap; Bonferroni {multiplicity} comparisons within metric/group",ci_level=.95,
                        posthoc=True,invalid_policy="invalid fits non-discoveries; computationally missing families excluded jointly across 19 methods"))
                baseline_indices=[METHODS.index(b) for b in VARIANTS]
                delta=boot[:,mi]-boot[:,baseline_indices].max(axis=1)
                pairs.append(dict(method=method,comparator="best_existing_resampled",aggregation=aggregation,subset=subset,coverage=cov,
                    metric=metric,effect_size=effect,n_families=len(idx),estimate=float(obs[mi]-obs[baseline_indices].max()),
                    method_power=float(obs[mi]),comparator_power=float(obs[baseline_indices].max()),
                    ci_low=float(np.quantile(delta,.025)),ci_high=float(np.quantile(delta,.975)),
                    simultaneous_low=float(np.quantile(delta,.025/12)),simultaneous_high=float(np.quantile(delta,1-.025/12)),
                    ci_method="stratified paired family bootstrap; baseline maximum recomputed each replicate; Bonferroni 12 new models within metric/group",ci_level=.95,posthoc=True,
                    invalid_policy="invalid fits non-discoveries; computationally missing families excluded jointly across 19 methods"))
        # Pooled descriptive means for every existing and new method, without requiring calibration pass.
        for m,method in enumerate(labels):
          for subset,gens in scenario_subsets(method).items():
           for cov in ("all",3,10,30):
            keep=meta.generator.isin(gens).to_numpy()&present[:,m]
            if cov!="all":keep &= meta.coverage.eq(cov).to_numpy()
            est,lo,hi=bootstrap_mean(x[keep,m],ex.bootstrap)
            agg.append(dict(method=method,subset=subset,coverage=str(cov),metric=metric,effect_size=effect,
                            n_families=int(keep.sum()),estimate=est,ci_low=lo,ci_high=hi,
                            ci_method="family percentile bootstrap; descriptive pooled family mean",ci_level=.95))
    # These compact family outcomes allow alternative intervals/reweightings without rereading chunks.
    ex.table("power/family_power",pd.concat(family_export,ignore_index=True),
             "All per-family power at alpha/q=.05 by effect; registered family IDs and completeness support later paired bootstraps. No hard-stress alternatives.","arbitrary paired forest plots, mechanism/coverage subsets")
    ex.table("power/paired_differences",pairs,"Each new model (H slot = frozen H_score_v1) vs A, every existing variant and resampled maximum; identical saved seed-20261102 counts, same genes/families, stratified family bootstrap. Intervals do not correct across all post-hoc subsets/metrics.","paired-difference forests, best-baseline and versus-A comparisons")
    ex.table("power/aggregate_metrics",agg,"Descriptive pooled family means across explicit scenario subsets, coverage and effect. Crossfit size adjustment is not a new calibrated model.","summary power rankings and coverage panels")


def read_legacy(ex,folder,method,benchmark,view):
    old={"airpart_day":"airpart","daesc_bb_linear":"daesc_bb","daesc_mix_linear":"daesc_mix","scdali_linear":"scdali"}.get(method)
    if not old:return []
    csv=folder/(old+".csv"); js=folder/(old+".jsonl")
    path=csv if csv.exists() else js
    if not path.exists():return []
    if path.suffix==".csv":
        import io
        rr=pd.read_csv(io.BytesIO(ex.read(path,"legacy_baseline"))).to_dict("records")
    else: rr=[json.loads(x) for x in ex.read(path,"legacy_baseline").splitlines() if x.strip()]
    ex.inputs[str(path.relative_to(ex.root))]["rows"]=len(rr)
    return [ex.normalize(r,method,dict(legacy=True,read_only_reuse=True),path,benchmark,view) for r in rr]


def frozen_tables(ex,benchmark,view):
    base=(ex.root/"benchmarks/results/cuomo_pseudotime/input" if view=="full" else
          ex.root/"benchmarks/results/cuomo_pseudotime/sensitivity"/view/"input") if benchmark=="pseudotime" else (
          ex.root/"data/processed/cuomo/benchmark_day0_day3" if view=="full" else ex.root/"data/processed/cuomo/sensitivity"/view)
    return base


def native_parameters(ex):
    """Base R reads saved native objects only. It cannot call any fitting entrypoint."""
    script=CODE_ROOT/"cluster/v3_report_native.R"
    dest=ex.out/"real/native_parameters.csv"
    dest.parent.mkdir(parents=True,exist_ok=True)
    rscript=ex.root/".envs/cluster-main/bin/Rscript"
    if not rscript.exists():rscript=Path("Rscript")
    try:
        result=subprocess.run([str(rscript),str(script),str(ex.root),str(dest)],capture_output=True,text=True,check=True)
        (ex.out/"real/native_export.log").write_text(result.stdout+result.stderr)
        df=pd.read_csv(dest)
        aux=Path(str(dest)+".outcomes.csv");raw=pd.read_csv(aux)
        ex.native_orphans=raw.loc[raw.orphan_gene_checkpoint.eq(True)].to_dict("records")
        ex.table("real/native_saved_outcomes",raw,"All read native terminal RDS outcomes, including orphan per-gene checkpoints; no refits. Hash compatibility is verified before supplementing missing outer chunks.","native completeness, warnings and rescued terminal outcomes")
        aux.unlink()
        for rel in set(df.source_path.dropna())|set(raw.source_path.dropna()):
            p=ex.root/rel
            if p.exists():ex.read(p,"native_saved_parameters")
        ex.table("real/native_parameters",df,
            "Saved native DAESC coefficients, variance/dispersion, likelihoods, iteration counts and orientation weights. No refits. Vector components retain names; wt retains saved donor labels where present. Native coefficients are not all commensurate.",
            "parameter agreement, optimizer diagnostics, orientation distributions, effect-vs-depth")
        return df
    except Exception as exc:
        ex.issues.append(dict(source_path=str(script),issue="native parameter extraction unavailable",detail=str(exc)))
        ex.table("real/native_parameters",[],"Unavailable native coefficients; error recorded in issues. Raw normalized outcomes remain exported.","parameter availability")
        return pd.DataFrame()


def md5_file(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream,lambda:hashlib.md5(usedforsecurity=False)).hexdigest()


def simulation_native_report(ex):
    """Audit native LR direction/df/output extraction, without correcting any p."""
    dest=ex.out/"simulation/native_parameters.csv";dest.parent.mkdir(parents=True,exist_ok=True)
    script=CODE_ROOT/"cluster/v3_report_sim_native.R"
    rscript=ex.root/".envs/cluster-main/bin/Rscript"
    if not rscript.exists():rscript=Path("Rscript")
    try:
        result=subprocess.run([str(rscript),str(script),str(ex.root),str(dest)],capture_output=True,text=True,check=True)
        (ex.out/"simulation/native_export.log").write_text(result.stdout+result.stderr)
        df=pd.read_csv(dest)
        for rel in df.source_path.dropna().unique():hash_file(ex,ex.root/rel,"native_simulation_parameters")
        if len(df):
            df["native_p_difference"]=(df.native_p-df.p_from_lr).abs()
            df["export_p_difference"]=(df.saved_row_p-df.native_p).abs()
            df["native_p_matches_reference"]=df.native_p_difference.le(1e-10).where(df.native_p.notna()&df.p_from_lr.notna())
            df["export_p_matches_native"]=df.export_p_difference.le(1e-10).where(df.saved_row_p.notna()&df.native_p.notna())
            feature=df.gene_id.str.extract(r"feature_(\d+)$",expand=False).astype(int)
            df["truth_effect"]=np.where(df.generator.isin(GENERATORS[-2:])|feature.lt(10),0.,feature.map({10:.25,11:.5,12:.8}))
        ex.table("simulation/native_parameters",df,
            "Saved native DAESC simulation coefficients, variance/phase weights, likelihoods, notes, LR, native reference df and recomputed tail probability. Native uses chi-square survival (linear df1, spline df3); p comparisons audit extraction/direction only, not theoretical validity. No p is replaced.",
            "parameter/optimizer distributions, LR-p consistency, inflation diagnostics")
        checks=[]
        if len(df):
            for key,sub in df.groupby(["method","coverage","generator"]):
                checks.append(dict(method=key[0],coverage=key[1],generator=key[2],n_rows=len(sub),
                    valid_native_p=int(sub.native_p.notna().sum()),negative_lr=int(sub.lr.lt(0).sum()),
                    reference_p_mismatches=int(sub.native_p_matches_reference.eq(False).sum()),
                    export_p_mismatches=int(sub.export_p_matches_native.eq(False).sum()),
                    largest_reference_p_difference=float(sub.native_p_difference.max()),
                    largest_export_p_difference=float(sub.export_p_difference.max()),
                    rejected_updates=int((sub.note.fillna("").str.contains("rejected",case=False)|sub.note_null.fillna("").str.contains("rejected",case=False)).sum()),
                    qualification="tail direction/df/extraction check only; cannot establish calibration or rule out every pipeline issue"))
        ex.table("simulation/native_audit_summary",checks,"Reproduction of native likelihood-ratio p-value calculation, per scenario. Saved native source and frozen hypotheses retained; discrepancies reported, never repaired.","native implementation audit and optimizer caveats")
    except Exception as exc:
        ex.issues.append(dict(source_path=str(script),issue="simulation native audit unavailable",detail=str(exc)))
        ex.table("simulation/native_parameters",[],"Native audit unavailable; normalized simulation rows still collected independently.","parameter availability")
        ex.table("simulation/native_audit_summary",[],"Native audit unavailable; reason in metadata/issues.","native audit availability")


def real_report(ex):
    real_methods=active_methods(ex)
    master_path=ex.root/"benchmarks/results/cuomo_pseudotime/input/genes.tsv"
    import io
    genes=pd.read_csv(io.BytesIO(ex.read(master_path,"frozen_input")),sep="\t")
    if "snp_id" in genes:
        pos=genes.snp_id.astype(str).str.split("_",expand=True)
        if pos.shape[1]>=2:
            genes["selected_snp_chromosome"]=pos[0];genes["selected_snp_position_bp"]=pd.to_numeric(pos[1],errors="coerce")
    ex.table("cohort/gene_annotation",genes,"Frozen gene universe and selected SNP/annotation/coverage screen fields. total_molecules is historical naming for read-SNP counts, not unique molecules.","gene annotation, coverage and candidate covariates")
    native=native_parameters(ex)
    # Keep raw native coefficients separate. Linear native b[x1] may supplement missing scalar effect.
    beta={}
    if len(native):
        sel=native[(native.parameter=="b")&native.method.str.endswith("_linear")&native.component.isin(["x1","2"])]
        beta={(r.benchmark,r.view,r.method,r.gene_id):r.value for r in sel.itertuples()}
    summaries=[]; curves=[]; concordance=[]; overlaps=[]; errors=[]; cost=[]; allframes=[]
    for benchmark in ("pseudotime","day0_day3"):
      for view in VIEWS:
        print("REPORT real",benchmark,view,flush=True)
        base=ex.root/("benchmarks/results/cuomo_pseudotime" if benchmark=="pseudotime" else "benchmarks/results/cuomo_day0_day3_v3")
        if view!="full":base=base/"sensitivity"/view
        inp=frozen_tables(ex,benchmark,view); elig=set(genes.gene_id)
        if (inp/"genes.tsv").exists():
            gview=pd.read_csv(io.BytesIO(ex.read(inp/"genes.tsv","frozen_input")),sep="\t")
            elig=set(gview.gene_id)
        eligibility=inp/"eligibility.tsv"
        if eligibility.exists():
            ef=pd.read_csv(io.BytesIO(ex.read(eligibility,"frozen_input")),sep="\t")
            if "eligible" in ef:
                ok=ef.eligible.astype(str).str.lower().isin(["true","1"]);elig=set(ef.loc[ok,"gene_id"])
            ex.table(f"cohort/eligibility_{benchmark}_{view}",ef,"Saved frozen eligibility, never relaxed based on p-values.","eligibility flow and heldout denominator",str(eligibility.relative_to(ex.root)))
        frames=[]
        # Legacy H real outputs were deleted (superseded); only their observed-null fit times,
        # which H_score_v1 reused, are kept in a hash-indexed archive for inclusive cost.
        prior_cost={}
        archive=ex.root/"logs/v3/H_legacy_null_archive"/f"{benchmark}_{view}.json.gz"
        if ex.hreg and archive.exists():
            import gzip
            saved=json.loads(gzip.decompress(ex.read(archive,"H_legacy_null_cost_archive")))
            prior_cost={g:number(v.get("null_seconds")) for g,v in saved.get("genes",{}).items()}
        for method in real_methods:
            new_method=method in MODELS or method==H_SCORE
            folder=base/("models" if new_method else "baselines")/method
            if not new_method and benchmark=="day0_day3":
                old=ex.root/("benchmarks/results/cuomo_day0_day3/all" if view=="full" else "benchmarks/results/cuomo_sensitivity/"+view)
                rr=read_legacy(ex,old,method,benchmark,view)
            else:rr=ex.chunks(folder,method,"real",benchmark,view)
            recovered=[z for z in ex.native_orphans if z["method"]==method and z["benchmark"]==benchmark and z["view"]==view]
            if recovered:
                already={z["gene_id"] for z in rr};expected_input=md5_file(inp/"counts.npz")
                expected_native=md5_file(ex.root/"methods/novel/v3/baseline_native.R")
                for z in recovered:
                    if z["gene_id"] in already:continue
                    verified=z.get("input_md5")==expected_input and z.get("source_md5")==expected_native
                    prov=dict(source=ex.reg.get("source") if verified else "UNVERIFIED_NATIVE_CHECKPOINT",protocol=ex.reg.get("protocol"),
                        native_input_md5=z.get("input_md5"),native_source_md5=z.get("source_md5"),terminal_native_checkpoint_recovered=True)
                    row=ex.normalize(z,method,prov,ex.root/z["source_path"],benchmark,view)
                    row["terminal_checkpoint_recovered"]=True;rr.append(row);already.add(row["gene_id"])
            byid={r["gene_id"]:r for r in rr}
            if len(byid)!=len(rr):raise ValueError(f"Duplicate real IDs {benchmark}/{view}/{method}")
            rows=[]
            for gid in genes.gene_id:
                r=byid.get(gid)
                if r is None:
                    status="unavailable_ineligible" if gid not in elig else "missing_result"
                    r=ex.normalize(dict(gene_id=gid,status=status,error="failed frozen eligibility or absent in view" if gid not in elig else "no saved output"),method,{},folder,benchmark,view)
                    r["present"]=False
                else:r["present"]=True
                r["eligible"]=gid in elig
                key=(benchmark,view,method,gid)
                if not np.isfinite(r["effect"]) and key in beta:
                    r["effect"]=number(beta[key]);r["effect_kind"]="native_linear_beta_logit; Mix sign depends on latent orientation"
                rows.append(r)
            df=pd.DataFrame(rows)
            df["numeric_but_ineligible"]=df.valid_p&~df.eligible
            df["usable_p"]=df.usable_p&df.eligible
            # Every saved number is retained. Inferential descriptive q uses usable p only, never gate.
            pp=np.where(df.usable_p,df.pvalue,1.)
            df["q_bh"]=adjust(pp);df["q_by"]=adjust(pp,True)
            df["candidate"]=(df.q_bh<=.05)&df.usable_p
            df["q_bh_eligible"]=np.nan
            mask=df.eligible.to_numpy();df.loc[mask,"q_bh_eligible"]=adjust(pp[mask])
            df["negative_log10_p"]=-np.log10(np.maximum(df.pvalue,np.finfo(float).tiny))
            df["pvalue_exact_zero"]=df.pvalue.eq(0)
            df["native_warning_or_nonconvergence"]=df.status.str.contains("reject|nonconverg|fail",case=False,regex=True)|df.warnings.fillna("").astype(str).ne("")
            # Resolution diagnostics do not invent fixed-binomial CIs for optionally stopped BC tests.
            df["precision_note"]=np.where(df.route.eq("Besag-Clifford"),"sequential p: fixed-n binomial CI invalid after early stop; saved n,k,h exported", "analytic/native or unavailable")
            if method==H_SCORE:
                reused=df.observed_null_reused.eq(True);fresh=df.observed_null_reused.eq(False)
                df["reused_observed_null_seconds"]=np.where(reused,df.gene_id.map(prior_cost),np.where(fresh,0.,np.nan))
                df["seconds_including_saved_reused_null"]=df.seconds+df.reused_observed_null_seconds
                df["cost_reuse_note"]="seconds is incremental; inclusive cost adds stored prior observed-null fit where known; no invented setup/retry cost"
                df["precision_note"]="fixed-B donor multiplier tail: saved Clopper-Pearson interval; resampling uncertainty conditional on fitted score, not model validity"
                low=np.where(df.usable_p,df.mc_tail_low.fillna(df.pvalue),1.)
                high=np.where(df.usable_p,df.mc_tail_high.fillna(df.pvalue),1.)
                df["q_bh_mc_lower"]=adjust(low);df["q_bh_mc_upper"]=adjust(high)
                df["candidate_mc_robust"]=df.q_bh_mc_upper.le(.05)&df.usable_p
                df["candidate_mc_possible"]=df.q_bh_mc_lower.le(.05)&df.usable_p
                df["mc_boundary_note"]="pointwise tail intervals propagated through BH; not simultaneous confidence for candidate set"
            frames.append(df)
            summaries.append(dict(method=method,benchmark=benchmark,view=view,expected=len(genes),present=int(df.present.sum()),
                eligible=int(df.eligible.sum()),valid=int(df.valid_p.sum()),usable=int(df.usable_p.sum()),
                missing=int((~df.present&df.eligible).sum()),ineligible=int((~df.eligible).sum()),
                candidate_count=int(df.candidate.sum()),by_candidate_count=int(((df.q_by<=.05)&df.usable_p).sum()),
                gate_status=gate_annotation(ex,method),native_warnings=int(df.native_warning_or_nonconvergence.sum()),
                effect_available=int(df.effect.notna().sum()),invalid_fraction=float((~df.usable_p).mean()),
                hypothesis="coarse day-group DAI" if method=="airpart_day" else "context-dependent allelic mean/heterogeneity; method-specific target",
                strict_replication_available=method!="F"))
            for q in np.unique(np.r_[.001,.005,.01,.025,.05,.1,.2,np.linspace(.01,.2,20)]):
              for correction in ("bh","by"):
                curves.append(dict(method=method,benchmark=benchmark,view=view,q_threshold=float(q),correction=correction,
                    candidates=int(((df["q_"+correction]<=q)&df.usable_p).sum()),denominator=len(df),valid=int(df.usable_p.sum())))
            for (failure,status),sub in df.groupby(["failure_type","status"],dropna=False):
                errors.append(dict(method=method,benchmark=benchmark,view=view,failure_type=failure,status=status,
                                   count=len(sub),denominator=len(df),fraction=len(sub)/len(df)))
            timing=df.seconds.dropna()
            rec=dict(method=method,benchmark=benchmark,view=view,recorded_genes=len(timing),
                total_recorded_elapsed_hours=float(timing.sum()/3600),median_seconds=float(timing.median()) if len(timing) else np.nan,
                q25_seconds=float(timing.quantile(.25)) if len(timing) else np.nan,q75_seconds=float(timing.quantile(.75)) if len(timing) else np.nan,
                p90_seconds=float(timing.quantile(.9)) if len(timing) else np.nan,p99_seconds=float(timing.quantile(.99)) if len(timing) else np.nan,
                mean_seconds=float(timing.mean()) if len(timing) else np.nan,
                cost_scope="sum of saved per-fit elapsed durations; excludes unrecorded retries/setup/shared learning; not allocation CPU-hours")
            for c in ("null_seconds","pilot_seconds","resample_seconds","analytic_seconds","resamples","pilot_resamples","peak_rss"):
                rec[c+"_median"]=float(df[c].median()) if df[c].notna().any() else np.nan
                rec[c+"_sum"]=float(df[c].sum()) if df[c].notna().any() else np.nan
            if method==H_SCORE:
                inclusive=df.seconds_including_saved_reused_null.dropna()
                rec.update(median_seconds_including_saved_reused_null=float(inclusive.median()) if len(inclusive) else np.nan,
                    total_hours_including_saved_reused_null=float(inclusive.sum()/3600) if len(inclusive) else np.nan,
                    known_inclusive_cost_genes=len(inclusive),reused_observed_null_count=int(df.observed_null_reused.eq(True).sum()),
                    inclusive_cost_missing_genes=int(df.seconds_including_saved_reused_null.isna().sum()),
                    cost_scope="incremental elapsed plus separate inclusive estimate using saved prior null time; no setup/retry/shared training allocation inferred")
            cost.append(rec)
        frame=pd.concat(frames,ignore_index=True);allframes.append(frame)
        ex.table(f"real/rows/{benchmark}_{view}",frame,
            "Complete gene×19-method rectangle; saved and missing/ineligible outcomes distinguished. BH/BY over all frozen genes with invalid p1 for adjustment only. All gates annotate only. Effects retain distinct scales.",
            "candidate/rank/volcano-style panels where effect valid, failure and cost scatter; any gene-level comparison")
        for value in ("pvalue","negative_log10_p","effect","q_bh","candidate"):
            wide=frame.pivot(index="gene_id",columns="method",values=value).reset_index();wide.columns.name=None
            ex.table(f"real/wide/{benchmark}_{view}_{value}",wide,
                f"Gene-aligned wide {value} for all methods; no raw chunks needed for scatter/heatmap plots. Not a shared effect estimand.","paired scatter, clustered heatmaps, UpSet")
        indexed={m:d.set_index("gene_id") for m,d in frame.groupby("method",sort=False)}
        for method in real_methods:
            a=indexed[method]
            for other in real_methods:
                b=indexed[other];common=a.usable_p&b.usable_p
                x=a.loc[common,"negative_log10_p"];y=b.loc[common,"negative_log10_p"]
                r,n=corr(x,y);lo,hi=correlation_ci(r,n)
                ca=set(a.index[a.candidate]);cb=set(b.index[b.candidate]);union=ca|cb;inter=ca&cb
                ef,nf=corr(a.effect,b.effect)
                concordance.append(dict(method=method,comparator=other,benchmark=benchmark,view=view,n_common_valid=n,
                    spearman_logp=r,spearman_low=lo,spearman_high=hi,ci_method="Fisher z approximation for Spearman; descriptive, gene dependence unmodeled",
                    intersection=len(inter),union=len(union),jaccard=len(inter)/len(union) if union else np.nan,
                    method_candidates=len(ca),comparator_candidates=len(cb),method_only=len(ca-cb),comparator_only=len(cb-ca),
                    effect_spearman_exploratory=ef,n_effect_pairs=nf,effect_scale_comparable=(method==other),
                    effect_note="saved effects may be different statistics/units; cross-method correlations exploratory only"))
        membership=frame.pivot(index="gene_id",columns="method",values="candidate").reindex(columns=real_methods).fillna(False)
        signatures=membership.apply(lambda r:"|".join(m for m in real_methods if r[m]),axis=1)
        sig=pd.DataFrame(dict(gene_id=membership.index,benchmark=benchmark,view=view,signature=signatures.to_numpy(),n_methods=membership.sum(axis=1).to_numpy()))
        ex.table(f"real/candidate_signatures/{benchmark}_{view}",sig,"Exact BH .05 candidate membership, including empty sets; not discoveries.","UpSet intersections, shared/unique candidate annotations")
        overlaps.extend(dict(benchmark=benchmark,view=view,signature=s,count=int(n)) for s,n in signatures.value_counts(dropna=False).items())
    ex.real_frames=allframes
    ex.table("real/method_summary",summaries,"Every method×benchmark×view with missingness/eligibility/candidate denominators. Gate is annotation only.","summary tables, candidate bars, failures and heldout flows")
    ex.table("real/candidate_count_curves",curves,"BH/BY candidate counts across q thresholds using frozen denominator.","threshold stability and candidate yield curves")
    ex.table("real/concordance",concordance,"Ordered method×method pairs, all benchmarks/views; candidates, Jaccard, p concordance. Empty union is undefined, not perfect agreement.","concordance heatmaps and overlap panels")
    ex.table("real/intersection_counts",overlaps,"Exact method-membership signatures and counts, including no-candidate genes.","UpSet bars and method-specific sets")
    ex.table("reliability/failures",errors,"Failure/status counts include ineligible, computationally missing, clock unavailable and native numeric outputs with warnings.","failure heatmaps and denominators")
    ex.table("cost/method_summary",cost,"Saved per-gene elapsed cost and diagnostic phases. Not measured wall-clock scalability or CPU allocation cost.","runtime distributions, runtime-versus-power/coverage tradeoffs")
    reliability_report(ex)


def reliability_report(ex):
    frames={(d.benchmark.iloc[0],d.view.iloc[0]):d for d in ex.real_frames};summary=[]
    for benchmark in ("pseudotime","day0_day3"):
      for method in active_methods(ex):
        def get(v):
            d=frames[benchmark,v]
            return d.loc[d.method.eq(method)].set_index("gene_id").copy()
        train=get("training");held=get("heldout");full=get("full")
        eligible=held.eligible&held.present&held.usable_p
        selected=train.candidate&eligible
        held["q_selected_training_candidates"]=np.nan
        held.loc[selected,"q_selected_training_candidates"]=adjust(held.loc[selected,"pvalue"])
        replicated=(held.q_selected_training_candidates<=.05)&selected
        rr=pd.DataFrame(dict(gene_id=train.index,method=method,benchmark=benchmark,
            training_present=train.present,training_eligible=train.eligible,training_p=train.pvalue,
            training_q=train.q_bh,training_candidate=train.candidate,training_effect=train.effect,
            heldout_present=held.present,heldout_eligible=held.eligible,heldout_valid=held.usable_p,
            heldout_p=held.pvalue,heldout_q_full=held.q_bh,heldout_q_eligible=held.q_bh_eligible,
            heldout_q_selected=held.q_selected_training_candidates,heldout_effect=held.effect,
            replicated_selected_bh=replicated,replicated_full_bh=train.candidate&held.candidate,
            strict_replication_available=method!="F"))
        ex.table(f"reliability/replication_rows/{benchmark}_{method}",rr,
            "Donor split replication. Selected-set BH includes only eligible valid heldout training candidates; unconditional retention also uses all training candidates. Full-universe and eligible-universe q are preserved. F artifacts transductive: strict independent replication unavailable.",
            "replication flow, train-vs-heldout p/effect scatter, forest plots")
        total=int(train.candidate.sum());tested=int(selected.sum());hits=int(replicated.sum())
        for denominator,den in (("all_training_candidates",total),("eligible_valid_heldout_training_candidates",tested)):
            lo,hi=wilson(hits,den);r,n=corr(train.effect,held.effect)
            summary.append(dict(method=method,benchmark=benchmark,comparison="training_to_heldout",view="heldout",
                denominator_policy=denominator,n_training_candidates=total,n_tested=tested,n_eligible=int(held.eligible.sum()),
                numerator=hits,denominator=den,estimate=hits/den if den else np.nan,ci_low=lo,ci_high=hi,
                ci_method="Wilson descriptive; genes dependent and selection-conditioned",effect_spearman=r,n_effect_pairs=n,
                strict_replication_available=method!="F",qualification="F transductive; not independent validation" if method=="F" else "few eligible heldout genes may preclude strong inference"))
        for view in ("reads_half","reads_quarter"):
            thin=get(view); common=full.usable_p&thin.usable_p;ca=full.candidate;cb=thin.candidate
            scatter=pd.DataFrame(dict(gene_id=full.index,method=method,benchmark=benchmark,view=view,
                full_p=full.pvalue,view_p=thin.pvalue,full_q=full.q_bh,view_q=thin.q_bh,
                full_effect=full.effect,view_effect=thin.effect,full_candidate=ca,view_candidate=cb,
                full_present=full.present,view_present=thin.present,view_eligible=thin.eligible,common_valid=common))
            ex.table(f"reliability/downsampling_rows/{benchmark}_{view}_{method}",scatter,
                "Matched saved full vs allele-wise thinned data; no new thinning. Candidate labels descriptive. Missing/invalid remain explicit.",
                "p/effect scatter, candidate retention, coverage-dependent robustness")
            hits=int((ca&cb).sum());den=int(ca.sum());lo,hi=wilson(hits,den)
            r,n=corr(full.loc[common,"negative_log10_p"],thin.loc[common,"negative_log10_p"]);ef,nf=corr(full.effect,thin.effect)
            summary.append(dict(method=method,benchmark=benchmark,comparison="full_to_downsample",view=view,
                numerator=hits,denominator=den,estimate=hits/den if den else np.nan,ci_low=lo,ci_high=hi,
                ci_method="Wilson descriptive, gene dependence unmodeled",n_common_valid=n,spearman_logp=r,effect_spearman=ef,n_effect_pairs=nf,
                view_candidates=int(cb.sum()),jaccard=hits/int((ca|cb).sum()) if (ca|cb).sum() else np.nan))
    ex.table("reliability/summary",summary,"Replication and read-thinning retention with explicit conditional/unconditional denominators; not truth-based power. No relaxed eligibility.","replication/robustness forest plots and overview tables")
    # Primary vs secondary are different biological contrasts, so agreement is descriptive only.
    cross=[]
    for m in active_methods(ex):
        da=frames["pseudotime","full"];db=frames["day0_day3","full"]
        a=da.loc[da.method.eq(m)].set_index("gene_id")
        b=db.loc[db.method.eq(m)].set_index("gene_id")
        r,n=corr(a.negative_log10_p.where(a.usable_p),b.negative_log10_p.where(b.usable_p))
        cross.append(dict(method=m,n_common_valid=n,spearman_logp=r,intersection=int((a.candidate&b.candidate).sum()),
                          primary_candidates=int(a.candidate.sum()),secondary_candidates=int(b.candidate.sum()),
                          qualification="different cell subsets and continuous vs binary contrasts; not replication"))
    ex.table("reliability/primary_secondary",cross,"Within-method primary vs secondary descriptive concordance; cannot establish replication of identical hypotheses.","primary-secondary sensitivity overview")


def cohort_report(ex):
    """Sums/histograms of frozen observations only; no smoothing, refit or thinning."""
    from scipy import sparse
    import io
    cohort=[];gene_stats=[];cell_stats=[]
    for benchmark in ("pseudotime","day0_day3"):
      for view in VIEWS:
        base=frozen_tables(ex,benchmark,view)
        if not (base/"counts.npz").exists():
            ex.issues.append(dict(source_path=str(base.relative_to(ex.root)),issue="frozen input unavailable",detail="no input QC/trajectory generated"));continue
        print("REPORT frozen input",benchmark,view,flush=True)
        g=pd.read_csv(io.BytesIO(ex.read(base/"genes.tsv","frozen_input")),sep="\t")
        m=pd.read_csv(io.BytesIO(ex.read(base/"cells.tsv","frozen_input")),sep="\t",low_memory=False)
        # Stream hash of large arrays; np.load reads a second time without keeping compressed bytes in RAM.
        hash_file(ex,base/"counts.npz","frozen_input")
        with np.load(base/"counts.npz") as z:
            a=z["A"];n=z["D"]
        if a.shape!=n.shape or a.shape!=(len(g),len(m)):raise ValueError(f"Frozen array alignment {base}")
        state=pd.to_numeric(m["state"] if "state" in m else m["group"],errors="coerce").to_numpy()
        if not np.isfinite(state).all():raise ValueError(f"Nonfinite frozen state {base}")
        bins=np.minimum((np.clip(state,0,1)*20).astype(int),19) if benchmark=="pseudotime" else state.astype(int)
        m=m.copy();m["state_bin"]=bins;m["benchmark"]=benchmark;m["view"]=view
        if "cell_id" not in m:
            m["cell_id"]=m["cell_name"] if "cell_name" in m else m["sample_id"]
        keep=[c for c in m if c in {"cell_id","donor","day","split","capture","state","pseudo","group","state_bin","benchmark","view","source_index","plate_id","experiment","sex","total_counts","n_alt_reads","n_total_reads","pct_counts_MT","pct_counts_ERCC","log10_total_counts","log10_total_features","PC1_top100hvgs","PC1_top500hvgs","princ_curve_scaled01"}]
        cells=m[keep].copy();cells["benchmark_read_sum"]=n.sum(axis=0);cells["benchmark_informative_genes"]=(n>0).sum(axis=0)
        umap=ex.root/"data/processed/cuomo/umap.tsv"
        if umap.exists():
            u=pd.read_csv(io.BytesIO(ex.read(umap,"frozen_embedding")),sep="\t");cells=cells.merge(u,on="cell_id",how="left",validate="one_to_one")
        ex.table(f"cohort/cells/{benchmark}_{view}",cells,"Frozen cell metadata, coverage and saved UMAP; embedding not refitted. capture/PCs are saved covariates, not new estimates.","UMAP/QC distributions, pseudotime-depth/capture, donor/split balance")
        dc=m.groupby(["donor","day","split"],dropna=False).size().reset_index(name="n_cells")
        dc["benchmark"]=benchmark;dc["view"]=view
        ex.table(f"cohort/donor_day/{benchmark}_{view}",dc,"Cell counts by biological donor/day/split; immutable donor labels.","cohort heatmap and donor split flow")
        donor_labels=np.asarray(m.donor.astype(str)); donors=np.unique(donor_labels)
        cohort.append(dict(benchmark=benchmark,view=view,n_genes=len(g),n_cells=len(m),n_donors=len(donors),
            n_days=m.day.nunique(),total_read_snp_counts=int(n.sum()),alt_read_snp_counts=int(a.sum()),
            input_source=str(base.relative_to(ex.root)),definition="counts are selected-SNP observations, not phased molecules"))
        gene_n=n.sum(axis=1);gene_a=a.sum(axis=1);covered=(n>0).sum(axis=1)
        gs=pd.DataFrame(dict(gene_id=g.gene_id,benchmark=benchmark,view=view,total_sum=gene_n,alt_sum=gene_a,
            n_informative_cells=covered,mean_nonzero_depth=np.divide(gene_n,covered,out=np.zeros(len(g)),where=covered>0),
            endpoint_cells=((n>0)&((a==0)|(a==n))).sum(axis=1),
            cells_depth1=(n==1).sum(axis=1),cells_depth2_4=((n>=2)&(n<=4)).sum(axis=1),
            cells_depth5_9=((n>=5)&(n<=9)).sum(axis=1),cells_depth10plus=(n>=10).sum(axis=1)))
        # Sparse aggregation: one observed cell maps to exactly one donor×state-bin group.
        keys=pd.MultiIndex.from_arrays([donor_labels,bins],names=["donor","state_bin"])
        gi,unique=pd.factorize(keys,sort=True);design=sparse.csr_matrix((np.ones(len(m)),(np.arange(len(m)),gi)),shape=(len(m),len(unique)))
        aa=np.asarray(design.T@a.T).T;nn=np.asarray(design.T@n.T).T
        cc=np.asarray(design.T@(n>0).T).T
        ends=np.asarray(design.T@((n>0)&((a==0)|(a==n))).T).T
        gm=unique.to_frame(index=False);gm.columns=["donor","state_bin"];gm["group_index"]=np.arange(len(gm))
        ex.table(f"cohort/trajectory_groups/{benchmark}_{view}",gm,"Observed donor×state-bin groups; missing gene/group trajectory rows have zero informative counts. Pseudotime bins are fixed [0,.05),..., [.95,1].", "donor coverage support for trajectory plots")
        nd=np.zeros(len(g),int)
        for donor in donors:nd += nn[:,gm.donor.eq(donor).to_numpy()].sum(axis=1)>0
        gs["n_informative_donors"]=nd;gene_stats.append(gs)
        pooled=[];hist=[]
        for start in range(0,len(g),100):
            stop=min(start+100,len(g));ii,jj=np.nonzero(nn[start:stop]>0);ii=ii+start
            tr=pd.DataFrame(dict(gene_id=g.gene_id.to_numpy()[ii],benchmark=benchmark,view=view,
                donor=gm.donor.to_numpy()[jj],state_bin=gm.state_bin.to_numpy()[jj],
                alt_sum=aa[ii,jj].astype(np.int64),total_sum=nn[ii,jj].astype(np.int64),
                informative_cells=cc[ii,jj].astype(int),endpoint_cells=ends[ii,jj].astype(int),
                alt_fraction=aa[ii,jj]/nn[ii,jj]))
            ex.table(f"cohort/donor_trajectories/{benchmark}_{view}_{start:04d}",tr,
                "Unphased ALT/total sums in frozen donor×state bins for every gene with informative counts; unsmoothed. ALT is not maternal/paternal. Enables independent donor intervals without raw matrices.",
                "all-gene trajectory examples, donor heterogeneity, depth and sparse endpoint panels")
        for statebin in sorted(gm.state_bin.unique()):
            ix=gm.state_bin.eq(statebin).to_numpy();an=aa[:,ix];nt=nn[:,ix];observed=nt>0
            sums=nt.sum(axis=1);als=an.sum(axis=1);k=observed.sum(axis=1)
            ratio=np.divide(als,sums,out=np.full(len(g),np.nan),where=sums>0)
            resid=an-ratio[:,None]*nt
            se=np.sqrt(np.divide(k,k-1,out=np.full(len(g),np.nan),where=k>1)*np.nansum(resid**2,axis=1))/np.where(sums>0,sums,np.nan)
            frac=np.divide(an,nt,out=np.full_like(an,np.nan),where=nt>0)
            equal=np.divide(np.nansum(frac,axis=1),k,out=np.full(len(g),np.nan),where=k>0)
            eqse=np.sqrt(np.divide(np.nansum((frac-equal[:,None])**2,axis=1),k-1,out=np.full(len(g),np.nan),where=k>1))/np.sqrt(np.maximum(k,1))
            critical=stats.t.ppf(.975,np.maximum(k-1,1))
            for i,gid in enumerate(g.gene_id):
                pooled.append(dict(gene_id=gid,benchmark=benchmark,view=view,state_bin=int(statebin),
                    alt_sum=int(als[i]),total_sum=int(sums[i]),n_donors=int(k[i]),alt_fraction=ratio[i],
                    ci_low=np.clip(ratio[i]-critical[i]*se[i],0,1),ci_high=np.clip(ratio[i]+critical[i]*se[i],0,1),
                    donor_equal_mean=equal[i],donor_equal_low=np.clip(equal[i]-critical[i]*eqse[i],0,1),
                    donor_equal_high=np.clip(equal[i]+critical[i]*eqse[i],0,1),
                    ci_method="donor-cluster delta ratio t interval; equal donor mean t interval; descriptive unphased counts"))
            # Histograms preserve sparse/monoallelic observations and depth strata by state.
            if view=="full":
                cells_bin=bins==statebin
                for i,gid in enumerate(g.gene_id):
                    av=a[i,cells_bin];nv=n[i,cells_bin]
                    for depth,mask in (("all_positive",nv>0),("depth1",nv==1),("depth2_4",(nv>=2)&(nv<=4)),("depth5plus",nv>=5)):
                        vals=av[mask]/nv[mask];counts,edges=np.histogram(vals,np.linspace(0,1,21))
                        hist.extend(dict(gene_id=gid,benchmark=benchmark,view=view,state_bin=int(statebin),depth_stratum=depth,
                            bin_left=float(edges[b]),bin_right=float(edges[b+1]),count=int(c),n_cells=int(mask.sum())) for b,c in enumerate(counts))
        ex.table(f"cohort/pooled_trajectories/{benchmark}_{view}",pooled,"Descriptive donor-binned raw ALT proportions, read-weighted and equal-donor summaries, donor-cluster uncertainty. No fitted biological trajectory or parental phasing.","trajectory ribbons and donor heterogeneity")
        if hist:ex.table(f"cohort/allele_histograms/{benchmark}_{view}",hist,"Raw allelic fraction histograms by gene/state/depth. Depth1 monoallelic observations cannot identify biological monoallelic expression.","allelic-distribution examples and depth artifact diagnostics")
        del a,n,aa,nn,cc,ends
    ex.table("cohort/summary",cohort,"Frozen cohort/input dimensions and read-SNP totals, all benchmark/views.","study design flow, depth/downsampling overview")
    ex.table("cohort/gene_coverage",pd.concat(gene_stats,ignore_index=True) if gene_stats else [],"Actual frozen-input coverage by gene/view; original screening columns preserved separately.","coverage/failure/candidate associations and read-retention panels")


def hash_file(ex,path,category):
    path=Path(path);st=path.stat();h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(8*1024*1024),b""):h.update(block)
    ex.inputs[str(path.relative_to(ex.root))]=dict(source_path=str(path.relative_to(ex.root)),category=category,
        bytes=st.st_size,mtime_ns=st.st_mtime_ns,source_sha256=h.hexdigest(),rows=None,
        stable_during_read=path.stat().st_mtime_ns==st.st_mtime_ns)


def metadata_report(ex):
    methods=[]
    for m in active_methods(ex):
        model=ex.root/"benchmarks/PROTOCOL_v3_H_SCORE.md" if m==H_SCORE else ex.root/"methods/novel/v3"/m/"MODEL.md"
        # Repository uses models/<id>/MODEL.md in some revisions; preserve whichever exists.
        if not model.exists():model=ex.root/"methods/novel/v3/models"/m/"MODEL.md"
        text=ex.read(model,"model_specification").decode() if model.exists() else "See registered v3 specifications and native adapters."
        methods.append(dict(method=m,definition=text,
            hypothesis="day-group coarse differential allelic imbalance" if m=="airpart_day" else "context-dependent allelic mean or heterogeneity; see specification",
            variant=m.split("_")[-1] if m not in MODELS and m!=H_SCORE else "standalone",
            own_generator=next(iter(set(GENERATORS)-scenario_subsets(m)["leave_own_generator_out"])),
            effect_warning="new scalar score projections are not alternative-fit slopes; native Mix orientation can flip sign",
            gate_status=gate_annotation(ex,m),
            interpretation="post-hoc candidates/performance; collection independent of gate"))
    ex.table("metadata/methods",methods,"All current method identities, hypotheses, source descriptions and own generator. No method omitted for failed calibration.","methods schematic labels, comparison legends")
    scenarios=[dict(coverage=c,generator=g,n_families=200,features_per_family=13,
        null_per_family=13 if g in GENERATORS[-2:] else 10,alternative_per_family=0 if g in GENERATORS[-2:] else 3,
        effects_json=clean_json([0.] if g in GENERATORS[-2:] else [0.,.25,.5,.8]),
        truth_target="mean trajectory",stress_test=g in GENERATORS[-2:]) for c in (3,10,30) for g in GENERATORS]
    ex.table("metadata/scenarios",scenarios,"Registered design; no new data generation. Stress scenarios contain no mean alternatives.","design grids and scenario facet labels")
    docs=["benchmarks/PROTOCOL_v3.md","benchmarks/PROTOCOL_v3_JO_FAST.md","methods/novel/v3/SPECIFICATIONS.md",
          "methods/novel/v3/COMMON.md","methods/novel/v3/simulation.py","cluster/PUBLICATION_REPORT_PLAN.md",
          "logs/v3/pipeline.json","logs/v3/jo_fast.json","logs/v3/resource_budget.json",
          "logs/v3/h_score_revision.json","benchmarks/PROTOCOL_v3_H_SCORE.md","benchmarks/H_SCORE_RESEARCH_20261104.md",
          "simulations/results/v3_H_score/confirmation/gate.json","cluster/v3_h_score.py","methods/novel/v3/h_score.py",
          "simulations/results/v3_calibration/confirmation/gate.json",
          "cluster/v3_publication_summary.py","cluster/v3_report_native.R","cluster/v3_report_sim_native.R",
          "cluster/test_v3_publication_summary.py","methods/baselines/vendor/DAESC/R/daesc.R",
          "cluster/PUBLICATION_FIGURE_COVERAGE.md","logs/v3/publication_entry_1535411/audit.json",
          "cluster/v3_prepare_publication_entry.py","logs/v3/publication_entry_1535411/cluster/v3_h_score.py",
          "logs/v3/publication_entry_1535411/submitted_script.sh","logs/v3/publication_entry_1535411/launch_verification.json",
          "logs/v3/publication_entry_1535411/report_environment_check.txt","logs/v3/publication_inventory_1535411.json",
          "logs/v3/protected_unavailable.json","PROMPT_codex_publication_summary_2026-11-04.md",
          "cluster/v3_h_shared_counts.py","cluster/v3_h_shared_counts.slurm","logs/v3/h_score_shared_counts.json",
          "cluster/v3_h_delete_superseded.py","logs/v3/H_deletion_20261104.json","logs/v3/H_legacy_null_archive/index.json"]
    for rel in docs:
        p=ex.root/rel
        if p.exists():
            dest=ex.out/"provenance"/rel;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(ex.read(p,"provenance"))
    historical=[]
    for base in ("simulations/results","benchmarks/results"):
        for p in sorted((ex.root/base).iterdir()):
            if p==ex.out:continue
            historical.append(dict(source_path=str(p.relative_to(ex.root)),scope="historical_or_current_inventory",
                                   definition="Directory/file inventoried only; current primary comparison uses canonical v3 confirmation and current real paths"))
    # Preserve already-saved legacy/ablation summaries in their own strata; no pooling with v3.
    for rel in ["benchmarks/results/cuomo_day0_day3/all/novel.csv",
                "benchmarks/results/cuomo_day0_day3/all/novel_bb_ablation.csv",
                "simulations/results/v1_development/summary.csv"]:
        p=ex.root/rel
        if p.exists():
            import io
            d=pd.read_csv(io.BytesIO(ex.read(p,"historical_summary")));d["source_path"]=rel;d["scope"]="historical_exploratory_separate_from_v3"
            ex.table("historical/"+p.stem+"_"+p.parent.name,d,"Previously saved historical/ablation table; distinct versions/denominators, never treated as v3 confirmation.","historical supplement, existing legacy ablation only",rel)
    ex.table("metadata/result_tree_inventory",historical,"Top-level result inventory with historical paths segregated.","provenance and study flow supplement")
    jobs=sorted(set(str(j.get("job")) for j in ex.reg.get("all_jobs",[]) if j.get("job")))
    jobs+= [str(i) for i in range(1533187,1533195)]
    jobs+=list(ex.hreg.get("jobs",{}).values())
    if ex.hshared.get("job"):jobs.append(str(ex.hshared["job"]))
    for name,cmd in (("slurm_accounting",["sacct","-j",",".join(jobs),"-X","-nP","--format=JobIDRaw,JobName,State,ExitCode,Elapsed,AllocCPUS,ReqMem,NodeList"]),
                     ("slurm_queue",["squeue","-u","adrianc","-h","-o","%i|%j|%T|%C|%m|%R"])):
        try:
            r=subprocess.run(cmd,capture_output=True,text=True,timeout=60)
            dest=ex.out/"provenance"/(name+".txt");dest.parent.mkdir(exist_ok=True);dest.write_text(r.stdout+r.stderr)
        except Exception as e:ex.issues.append(dict(source_path=name,issue="scheduler metadata unavailable",detail=str(e)))


def h_score_report(ex):
    """Independent fresh-count H validation (seed 20261104), comparable strata 0-53 only.

    Comparisons against other models use the shared-count H run in the main simulation tables;
    these fresh outcomes are never gene-paired with seed-20261102 results."""
    if not ex.hreg:return
    metrics=[];powers=[];hist=[];qq=[];auc=[];cost=[];checks=[];allfamily=[];status_rows=[]
    ex.table("metadata/H_score_scenarios",[dict(method=H_SCORE,**s,expected_families=200,features_per_family=13,expected_rows=2600,
        confirmation_seed=20261104,training_seed=20261102,maximum_draws=9999,simulation_namespace="H_score_confirmation_seed20261104") for s in h_strata()],
        "Comparable 54-stratum fresh H validation grid (registered indices 0-53: continuous, 20 donors). Strata 54-131 cancelled/deleted as non-comparable. Independent of saved gate and completion.","H design/factor grid and publication denominators")
    root=ex.root/"simulations/results/v3_H_score/confirmation"
    ids=[f"family_{f}_feature_{k}" for f in range(200) for k in range(13)]
    fam=np.repeat(np.arange(200),13)
    for spec in h_strata():
        index=spec["stratum_index"];folder=root/f"stratum_{index:03d}"
        print("REPORT H fresh",index,spec,flush=True)
        shared=dict(method=H_SCORE,**spec,scenario=f"H_score/stratum_{index:03d}",
            simulation_namespace="H_score_confirmation_seed20261104",confirmation_seed=20261104,
            gate_status=gate_annotation(ex,H_SCORE),pairing="fresh independent validation counts; paired comparisons use shared seed-20261102 counts in simulation/ calibration/ power/ tables")
        saved=ex.chunks(folder,H_SCORE,"H_score_simulation")
        lookup={r["gene_id"]:r for r in saved}
        if len(lookup)!=len(saved):raise ValueError(f"Duplicate H outcomes: {folder}")
        truth=np.zeros(2600) if spec["generator"] in ("variance_only","capture_confounded") else np.tile([0.]*10+[.25,.5,.8],200)
        rows=[]
        for i,gid in enumerate(ids):
            row=lookup.get(gid)
            if row is None:
                row=ex.normalize(dict(gene_id=gid,status="missing_result"),H_SCORE,{},folder)
                row["present"]=False
            else:
                row["present"]=True
                if (number(row.get("truth_effect"))!=truth[i] or row.get("family")!=int(fam[i]) or
                    any(row.get(k)!=spec[k] for k in ("coverage","generator","design","donors"))):
                    row["usable_p"]=False;row["provenance_compatible"]=False
                    ex.issues.append(dict(source_path=row["source_path"],issue="H truth/stratum mismatch",detail=gid))
            row.update(**shared,gene_id=gid,family=int(fam[i]),truth_effect=float(truth[i]));rows.append(row)
        df=pd.DataFrame(rows);valid=df.usable_p.to_numpy(bool);present=df.present.to_numpy(bool)
        p=np.where(valid,df.pvalue.to_numpy(float),1.);null=truth==0;alt=~null
        pm=p.reshape(200,13);tm=truth.reshape(200,13);vm=valid.reshape(200,13)
        complete=bool(present.all() and df.provenance_compatible.all() and len(list(folder.glob("chunk_*.json")))==100)
        shared.update(complete=complete,present_rows=int(present.sum()),expected_rows=2600,valid_rows=int(valid.sum()))
        ex.table(f"H_score/simulation/rows/stratum_{index:03d}",df,
            "All 2600 registered fresh H feature IDs, full diagnostics and explicit missing placeholders. IDs are not shared-count pairs with legacy runs; seed/stratum/version retained.",
            "H-specific simulation, score/null diagnostics, failure/coverage/MC plots")
        for (failure,status),sub in df.groupby(["failure_type","status"],dropna=False):
            status_rows.append(dict(**shared,failure_type=failure,status=status,count=len(sub),denominator=2600))
        for group,mask in (("all",np.ones(2600,bool)),("null",null),("alternative",alt)):
            count=int(mask.sum());bad=int(np.sum(mask&~valid));lo,hi=wilson(bad,count)
            metrics.append(dict(**shared,metric="invalid_rate",alpha=np.nan,truth_group=group,estimate=bad/count if count else np.nan,
                ci_low=lo,ci_high=hi,numerator=bad,denominator=count,invalid_policy="missing and invalid distinguished by present",ci_method="Wilson descriptive",ci_level=.95))
            sec=df.loc[mask,"seconds"].dropna()
            cost.append(dict(**shared,truth_group=group,recorded_times=len(sec),median_seconds=float(sec.median()) if len(sec) else np.nan,
                q25_seconds=float(sec.quantile(.25)) if len(sec) else np.nan,q75_seconds=float(sec.quantile(.75)) if len(sec) else np.nan,
                total_recorded_elapsed_hours=float(sec.sum()/3600),observed_null_reused=int(df.loc[mask,"observed_null_reused"].eq(True).sum())))
        cutoffs=np.zeros(2600);thresholds=[]
        for fold in range(5):
            train=(fam%5!=fold)&null;test=fam%5==fold;cut=empirical_cutoff(p[train]);cutoffs[test]=cut
            thresholds.append(dict(**shared,fold=fold,alpha=.05,threshold=cut,threshold_rule="p<threshold",
                calibration_null=int(train.sum()),test_null=int((test&null).sum()),
                calibration_rejects=int(np.sum((p<cut)&train)),test_null_rejects=int(np.sum((p<cut)&test&null))))
        adjusted=(p<cutoffs)&valid;insample=(p<empirical_cutoff(p[null]))&valid
        family_rows=[];power_family=[];passref=None
        for alpha in ALPHAS:
            nominal=(p<alpha)&valid;worst=nominal|~valid
            for policy,k,n in (("invalid_as_rejection_gate",int(np.sum(worst&null)),int(null.sum())),
                               ("invalid_excluded",int(np.sum(nominal&null)),int(np.sum(null&valid))),
                               ("invalid_as_nonrejection",int(np.sum(nominal&null)),int(null.sum()))):
                lo,hi=wilson(k,n)
                metrics.append(dict(**shared,metric="type_i",alpha=alpha,estimate=k/n if n else np.nan,ci_low=lo,ci_high=hi,
                    numerator=k,denominator=n,invalid_policy=policy,ci_method="Wilson 95%; registered reference",ci_level=.95))
            bh=np.stack([adjust(z) for z in pm])<=alpha
            ppworst=np.where((tm==0)&~vm,0.,pm);bhworst=np.stack([adjust(z) for z in ppworst])<=alpha
            for policy,hits in (("invalid_as_nonrejection",bh),("invalid_null_as_rejection_gate",bhworst)):
                fp=(hits&(tm==0)).sum(axis=1);rejections=hits.sum(axis=1);fdp=fp/np.maximum(rejections,1)
                bseed=reporting_seed(20261104,"H-score-gate",index)
                estimate,lo,hi=bootstrap_mean(fdp,ex.bootstrap,bseed)
                metrics.append(dict(**shared,metric="fdr",alpha=alpha,estimate=estimate,ci_low=lo,ci_high=hi,
                    numerator=float(fdp.sum()),denominator=200,invalid_policy=policy,
                    ci_method="2000 independent-family percentile bootstrap, H registered seed",ci_level=.95))
                ef,lw,hw=bootstrap_mean((fp>0).astype(float),ex.bootstrap,bseed)
                metrics.append(dict(**shared,metric="fwer",alpha=alpha,estimate=ef,ci_low=lw,ci_high=hw,invalid_policy=policy,
                    ci_method="family percentile bootstrap",ci_level=.95))
                if alpha==.05 and policy=="invalid_null_as_rejection_gate":
                    wlo,whi=wilson(int(np.sum(worst&null)),int(null.sum()))
                    passref=dict(**shared,metric="joint_gate_scenario",alpha=.05,estimate=float(complete and whi<=.065 and hi<=.065),
                        type_i_upper=whi,fdr_upper=hi,invalid_policy="registered H worst-case type-I AND family FDR",ci_method="unchanged 0.065 bounds")
                    metrics.append(passref)
                for f in range(200):family_rows.append({**shared,"family":f,"alpha":alpha,"invalid_policy":policy,
                    "fdp":float(fdp[f]),"false_positive":int(fp[f]),"rejections":int(rejections[f]),"fwer":bool(fp[f]>0),
                    "present_rows":int(present.reshape(200,13)[f].sum()),"valid_rows":int(vm[f].sum())})
            # Power remains non-discovery for failed fits; worst-case null accounting is calibration-only.
            if alt.any():
                for effect in ("all",.25,.5,.8):
                    mask=alt if effect=="all" else truth==effect;mm=mask.reshape(200,13)
                    tests=[("nominal",nominal),("family_bh",bh.ravel())]
                    if alpha==.05:tests += [("size_adjusted_crossfit",adjusted),("size_adjusted_insample",insample)]
                    for metric,hits in tests:
                        den=mm.sum(axis=1);vals=(hits.reshape(200,13)&mm).sum(axis=1)/np.maximum(den,1)
                        est,lo,hi=bootstrap_mean(vals,ex.bootstrap)
                        powers.append(dict(**shared,metric=metric,effect_size=str(effect),alpha=alpha,estimate=est,ci_low=lo,ci_high=hi,
                            numerator=int(np.sum(hits&mask)),denominator=int(mask.sum()),achieved_null_size=float(np.sum(hits&null)/null.sum()),
                            invalid_policy="invalid_as_nonrejection",ci_method="family percentile bootstrap 95%",ci_level=.95))
                        if alpha==.05:
                            power_family.extend(dict(**shared,metric=metric,effect_size=str(effect),family=f,family_power=float(v),
                                complete_family=bool(present.reshape(200,13)[f].all())) for f,v in enumerate(vals))
        ex.table(f"H_score/simulation/families/stratum_{index:03d}",family_rows,"Fresh H family FDP/FWER for seven thresholds and both failure policies; gate uses worst-case null rejection.","H FDR distributions and family resampling")
        ex.table(f"H_score/power/thresholds/stratum_{index:03d}",thresholds,"Five-fold family size adjustment; thresholds learned on disjoint families, achieved null size retained.","H size-adjustment/coverage diagnostics")
        allfamily.extend(power_family)
        if alt.any():
            curves=[]
            for policy,keep in (("invalid_as_p1",np.ones(2600,bool)),("valid_only",valid)):
                cc,aa=roc_metrics(p[keep],alt[keep],fam[keep])
                curves.extend({**shared,"invalid_policy":policy,**z} for z in cc)
                auc.extend({**shared,"invalid_policy":policy,**z} for z in aa)
            ex.table(f"H_score/power/roc_pr/stratum_{index:03d}",curves,"Exact fresh-H ROC/PR points, both failure policies, no baseline pairing across simulation namespaces.","H ROC/PR and low-FPR panels")
        nullp=p[null&valid]
        if len(nullp):
            for q in np.linspace(.001,.999,1001):
                rank=max(1,min(len(nullp),int(np.ceil(q*len(nullp)))))
                qq.append(dict(**shared,quantile=q,expected_p=q,observed_p=float(np.quantile(nullp,q)),n_valid_null=len(nullp),
                    uniform_order_reference_low=float(stats.beta.ppf(.025,rank,len(nullp)+1-rank)),
                    uniform_order_reference_high=float(stats.beta.ppf(.975,rank,len(nullp)+1-rank)),
                    ci_method="iid uniform order reference; not family-adjusted confidence bands"))
            counts,edges=np.histogram(nullp,np.linspace(0,1,21))
            hist.extend(dict(**shared,bin_left=edges[i],bin_right=edges[i+1],count=int(n),n_valid_null=len(nullp),invalid_null=int(np.sum(null&~valid))) for i,n in enumerate(counts))
        gate_strata=ex.hgate.get("strata",[])
        if not isinstance(gate_strata,list):gate_strata=[]
        reference=next((r for r in gate_strata if isinstance(r,dict) and r.get("index")==index),None)
        checks.append(dict(**shared,recomputed_pass=bool(passref and passref["estimate"]),saved_gate_pass=reference.get("pass_gate") if reference else None,
            saved_gate_complete=reference.get("complete") if reference else None,
            saved_type_i_upper=reference.get("type1_worst_case_wilson",[None,None])[1] if reference else None,
            recomputed_type_i_upper=passref["type_i_upper"],saved_fdr_upper=reference.get("fdr_bootstrap_upper") if reference else None,
            recomputed_fdr_upper=passref["fdr_upper"],collection_independent_of_gate=True))
    ex.h_summary=metrics
    for name,data,desc,fig in [
        ("calibration/scenario_metrics",metrics,"All 54 comparable fresh validation strata, including incomplete and failed ones; registered H worst-case FDR and descriptive p1 policy remain distinct.","H independent-validation calibration heatmaps/forests and alpha curves"),
        ("calibration/null_qq",qq,"1001 valid-null quantiles per H stratum with explicitly iid reference bands.","H QQ panels"),
        ("calibration/null_histograms",hist,"20 valid-null p bins with invalid denominator retained.","H null histograms"),
        ("power/scenario_metrics",powers,"Fresh-count H power by effect/alpha/coverage, including nominal/BH/crossfit size adjustment. Independent replication of the shared-count H power; not paired with other models.","H validation power panels"),
        ("power/auc",auc,"H AUC/pAUC/AP with independent-family jackknife intervals.","H ROC/PR area comparisons"),
        ("cost/scenario_summary",cost,"Recorded fresh-H per-fit elapsed time; no null-refit bootstrap. Reuse and failures retained.","H runtime/stress and timeout panels"),
        ("reliability/failures",status_rows,"H failure/status counts in every registered stratum.","H failure heatmaps"),
        ("calibration/gate_reproduction",checks,"Saved gate values are optional annotations. Missing/failed gate never prevents calculation; mismatches exposed.","gate audit and completion")]:
        ex.table("H_score/"+name,data,desc,fig)
    pf=pd.DataFrame(allfamily)
    ex.table("H_score/power/family_power",pf,"Fresh H family-level power, with namespace and all scenario factors. Never merge by gene_id with seed20261102 counts.","arbitrary H subsets and later marginal comparisons")
    hr=pd.DataFrame(metrics);passes=hr[hr.metric.eq("joint_gate_scenario")];rankings=[];aggregate=[]
    profiles={"primary_continuous20":lambda d:(d.design=="continuous")&(d.donors==20),
        "existing_and_stress":lambda d:d.generator.isin(GENERATORS[:4]+GENERATORS[-2:]),
        "new_generators":lambda d:d.generator.isin(MODELS),
        "leave_own_generator_out":lambda d:d.generator!="H"}
    profiles.update({f"coverage_{c}":lambda d,c=c:d.coverage==c for c in (3,10,30)})
    for name,select in profiles.items():
        ss=passes.loc[select(passes)]
        rankings.append(dict(method=H_SCORE,profile=name,scenarios_evaluated=len(ss),scenarios_complete=int(ss.complete.sum()),
            scenarios_passed=int(ss.estimate.sum()),simulation_namespace="H_score_confirmation_seed20261104",
            qualification="independent fresh draws of the same 54 comparable scenarios; validation of H, not a paired comparison"))
        if len(pf):
            for (metric,effect),ss in pf.loc[select(pf)].groupby(["metric","effect_size"]):
                vals=ss.loc[ss.complete_family,"family_power"];estimate,lo,hi=bootstrap_mean(vals,ex.bootstrap)
                aggregate.append(dict(method=H_SCORE,profile=name,metric=metric,effect_size=effect,n_families=len(vals),estimate=estimate,
                    ci_low=lo,ci_high=hi,ci_method="family percentile bootstrap; profile-specific descriptive mean",
                    simulation_namespace="H_score_confirmation_seed20261104"))
    ex.table("H_score/calibration/rankings",rankings,"Fresh-count H validation profiles over the 54 comparable strata (unchanged 0.065 thresholds per stratum).","H independent validation by generator subset/coverage")
    ex.table("H_score/power/aggregate_metrics",aggregate,"Fresh-count H validation power profile means over the 54 comparable strata.","H validation overview and sensitivity panels")


def h_nuisance_profiles(ex):
    if not ex.hreg:return
    genes=pd.read_parquet(ex.out/"cohort/gene_annotation.parquet").set_index("gene_id")
    artifacts={}
    for frame in ex.real_frames:
        h=frame.loc[frame.method.eq(H_SCORE)];rows=[]
        if not len(h):continue
        kind=h.benchmark.iloc[0];view=h.view.iloc[0]
        grid=np.linspace(0,1,101) if kind=="pseudotime" else np.array([0.,1.])
        for row in h.itertuples():
            theta=json.loads(row.null_theta_json)
            if not theta or len(theta)!=4 or row.gene_id not in genes.index:continue
            chrom=str(genes.loc[row.gene_id,"snp_id"]).split("_")[0]
            if chrom not in artifacts:artifacts[chrom]=ex.optional_json(f"benchmarks/results/cuomo_pseudotime/artifacts/fold_{chrom}.json")
            art=artifacts[chrom]
            profile=art.get("dispersion")
            if not profile:continue
            learned=np.interp(grid,np.linspace(0,1,len(profile)),profile)
            logk=theta[1]+theta[3]*learned
            rows.extend(dict(method=H_SCORE,gene_id=row.gene_id,benchmark=kind,view=view,state=float(t),
                log_kappa=float(k),kappa=float(np.exp(k)),dynamic_dispersion_loading=float(theta[3]),
                donor_sd=float(np.exp(theta[2])),observed_null_reused=row.observed_null_reused,
                null_success=row.null_success,status=row.status,p_available=row.valid_p,
                qualification="stored null nuisance profile only; no alternative mean fit or profile confidence interval") for t,k in zip(grid,logk))
        ex.table(f"H_score/real/nuisance_profiles/{kind}_{view}",rows,
            "Dynamic precision reconstructed from saved H null parameters and frozen chromosome-excluded dispersion profiles. No fitting; binary input shows only0/1. Not an alternative mean trajectory.",
            "H state-dependent nuisance dispersion, coverage/failure stratification and score-method explanation")


def artifact_report(ex):
    rows=[]
    roots=[ex.root/"simulations/results/v3_calibration/confirmation/training",
           ex.root/"benchmarks/results/cuomo_pseudotime/artifacts"]
    for base in roots:
        if not base.exists():continue
        files=sorted(base.glob("*/artifact.json"))+sorted(base.glob("fold_*.json"))
        # Keep complete independently learned metadata; never rerun the learner.
        for p in files:
            try:
                obj=json.loads(ex.read(p,"saved_learning_artifact"))
                rows.append(dict(source_path=str(p.relative_to(ex.root)),scope="simulated_training" if "simulations" in p.parts else "real_discovery_fold",
                    learning_seconds=number(obj.get("learning_seconds")),source_hash=obj.get("source",""),artifact_json=clean_json(obj)))
            except Exception as e:ex.issues.append(dict(source_path=str(p.relative_to(ex.root)),issue="artifact unreadable",detail=str(e)))
    ex.table("cost/saved_training_artifacts",rows,"Independent saved simulation-family and cross-chromosome discovery artifacts, including learning cost if recorded. Real view reuse is explicit in each row's provenance; no claim of independent F weights.","shared training cost, nuisance/learning distributions, provenance")


def finalize(ex):
    cal=pd.DataFrame(ex.cal_records);real=pd.read_parquet(ex.out/"real/method_summary.parquet")
    ranks=pd.read_parquet(ex.out/"calibration/rankings.parquet")
    power=pd.read_parquet(ex.out/"power/aggregate_metrics.parquet")
    auc=pd.read_parquet(ex.out/"power/auc.parquet")
    costs=pd.read_parquet(ex.out/"cost/method_summary.parquet")
    rel=pd.read_parquet(ex.out/"reliability/summary.parquet")
    overview=[]
    for method in active_methods(ex):
        r=real[(real.method==method)&real.benchmark.eq("pseudotime")&real.view.eq("full")]
        c=cal[(cal.method==method)&cal.alpha.eq(.05)]
        rec=dict(method=method,gate_status=gate_annotation(ex,method),
            type_i_median=float(c[(c.metric=="type_i")&c.invalid_policy.eq("invalid_as_rejection_gate")].estimate.median()),
            fdr_median=float(c[c.metric.eq("fdr")].estimate.median()),primary_candidates=int(r.candidate_count.sum()) if len(r) else None,
            primary_valid=int(r.valid.sum()) if len(r) else None,
            calibration_design="identical saved seed-20261102 counts, continuous20, 54 scenarios",
            overview_comparability="all methods evaluated on identical simulated counts; real data on identical frozen genes")
        for subset in ("all","existing_and_stress","new_generators","leave_own_generator_out"):
            rr=ranks[(ranks.method==method)&ranks.subset.eq(subset)&ranks.coverage.eq("all")]
            rec["scenarios_passed_"+subset]=int(rr.scenarios_passed.sum())
            rec["scenarios_expected_"+subset]=int(rr.scenarios_expected.sum())
        if method==H_SCORE and ex.h_summary:
            # Independent fresh-count validation of the same 54 scenarios, reported alongside, never mixed.
            hj=pd.DataFrame(ex.h_summary);hv=hj[hj.metric.eq("joint_gate_scenario")]
            rec["fresh_validation_scenarios_passed"]=int(hv.estimate.sum());rec["fresh_validation_scenarios_expected"]=len(hv)
            hc=hj[hj.alpha.eq(.05)]
            rec["fresh_validation_type_i_median"]=float(hc[(hc.metric=="type_i")&hc.invalid_policy.eq("invalid_as_rejection_gate")].estimate.median())
            rec["fresh_validation_fdr_worst_case_median"]=float(hc[hc.metric.eq("fdr")&hc.invalid_policy.eq("invalid_null_as_rejection_gate")].estimate.median())
        for metric in ("family_bh","nominal","size_adjusted_crossfit"):
            rr=power[(power.method==method)&power.subset.eq("all")&power.coverage.eq("all")&power.effect_size.eq("all")&power.metric.eq(metric)]
            rec[metric+"_power"]=float(rr.estimate.iloc[0]) if len(rr) else np.nan
        rr=auc[(auc.method==method)&auc.metric.eq("auc")&auc.invalid_policy.eq("invalid_as_p1")]
        rec["auc_scenario_median"]=float(rr.estimate.median())
        rr=costs[(costs.method==method)&costs.benchmark.eq("pseudotime")&costs.view.eq("full")]
        rec["primary_median_seconds"]=float(rr.median_seconds.iloc[0]) if len(rr) else np.nan
        rec["primary_cost_scope"]="recorded per-fit elapsed; shared learning/retries excluded"
        if method==H_SCORE:
            rec["primary_cost_scope"]="incremental H score time; inclusive saved-null estimate in separate column"
            rec["primary_median_seconds_including_saved_reused_null"]=float(rr.median_seconds_including_saved_reused_null.iloc[0]) if len(rr) else np.nan
        rr=rel[(rel.method==method)&rel.benchmark.eq("pseudotime")&rel.comparison.eq("training_to_heldout")&rel.denominator_policy.eq("all_training_candidates")]
        rec["heldout_replication_unconditional"]=float(rr.estimate.iloc[0]) if len(rr) else np.nan
        rec["strict_replication_available"]=method!="F"
        overview.append(rec)
    overview=ex.table("overview/method_comparison",overview,"One row per method: all scenario subsets, calibration, power, AUC, candidates, heldout replication and cost. No scalar winner; statistics describe different targets and uncertainty is in detailed tables.","publication overview, summary comparison table")
    unavailable=[
        ("alternative_effect_bias_rmse_and_ci_coverage","Many new methods save null scores or no alternative effect/SE; generator magnitude is not a common regression estimand. Native parameters are exported without treating them as shared truth."),
        ("fitted_new_model_trajectories","Full alternative fits/pointwise trajectory uncertainty were not saved; raw donor-binned counts are exported instead, without fitting a curve."),
        ("strict_F_replication","Cross-chromosome RNA segment information is transductive; no independent heldout segment weights exist."),
        ("B_penetrance_D_lfdr","Null-only fitting does not identify these secondary quantities."),
        ("v3_mechanism_ablations","No new ablation models fitted; existing legacy BB ablation preserved separately."),
        ("cross_study_validation_external_truth","Single Cuomo cohort, no independently profiled truth labels or external study; known dynamic genes are circular corroboration."),
        ("parental_allele_origin","Selected SNP ALT/REF counts are not parentally phased; raw ALT fractions never called maternal/paternal."),
        ("complete_peak_memory_cpu_scalability","RSS not saved for most fits; elapsed durations are not allocation CPU-hours, and no scaling experiment is run."),
        ("secondary_spline_kernel_baselines","Protected day0/day3 baseline reuse provides four original variants; separate spline/RBF variants absent are recorded as unavailable, not fabricated."),
        ("spatial_or_multicohort_figures","No spatial data or additional cohort; literature panels are not copied into unsuitable study design."),
        ("genomewide_enrichment_truth","No new external annotation/enrichment analysis; saved gene annotation and complete candidate sets support later explicitly exploratory work."),
        ("sequential_tail_fixed_n_intervals","Early stopped BC tests cannot use ordinary fixed-n binomial intervals; n/k/stopping/floors are preserved for appropriate later precision analyses.")]
    if ex.hreg:unavailable += [("legacy_H_outputs","Superseded legacy H simulation/real outputs and fresh H strata 54-131 (binary/donor stress, non-comparable) were deleted by user decision; see provenance/logs/v3/H_deletion_20261104.json. Only legacy observed-null fit times reused by H_score_v1 are archived."),
        ("H_score_component_donor_scatter","Per-donor score matrices/component observed contributions were not saved. Projection/eigenvalue/statistic/MC diagnostics are retained; no scores are recomputed."),
        ("H_dynamic_profile_confidence_bands","Nuisance profile estimates can be reconstructed from saved null parameters, but pointwise nuisance SE/covariance was not saved. No new refits for confidence bands.")]
    ex.table("metadata/unavailable_metrics",[dict(metric=m,reason=r) for m,r in unavailable],"Quantities not identifiable or not saved; no additional model/biological analysis performed to fill gaps.","limitations and unavailable-panel annotations")
    # Check the published control numbers descriptively, never change the gate.
    expected={"M":52,"J":51,"A":40,"H":40,"airpart_day":19,"daesc_bb_linear":17,"scdali_linear":11,"daesc_mix_linear":0,"daesc_mix_spline":0}
    if ex.hreg:expected.pop("H")  # legacy H superseded and deleted; H slot is H_score_v1 (no prior control number)
    controls=[]
    for method,value in expected.items():
        got=int(overview.loc[overview.method.eq(method),"scenarios_passed_all"].iloc[0])
        controls.append(dict(method=method,metric="scenarios_passed_all",expected=value,observed=got,match=got==value))
        if got!=value:ex.issues.append(dict(source_path="calibration/rankings",issue="control-number mismatch",detail=f"{method}: expected {value}, observed {got}; report retained, no thresholds changed"))
    ex.table("metadata/reproduction_checks",controls,"Cross-check prior descriptive counts; mismatches exposed without changing results or gate.","reproducibility supplement")
    ex.table("metadata/source_availability",ex.availability,"Source chunk/row availability before padding; missing methods/views never silently omitted.","execution and completeness flow")
    ex.table("metadata/issues",ex.issues,"Read/provenance/availability issues, including optional metadata failures; no gate-based omission.","limitations and execution diagnostics")
    ex.table("provenance/source_files",list(ex.inputs.values()),"Exact input hashes/size/mtime/rows, including chunks, frozen inputs and native objects. No source data overwritten.","reproducibility and provenance")
    # Data dictionary is generated from exact written schemas, including every partition.
    dictionary=["# Data dictionary", "",LABEL,"",
        "All numeric intervals are pointwise unless a simultaneous family is explicitly named. Every table is available as CSV and Zstandard Parquet. Partition names identify coverage/generator or benchmark/view. Missing numeric values mean unavailable, never zero. Method metadata is attached to every table; cohort/provenance tables use not_applicable.","",
        "Definitions: nominal rejection uses p<alpha; ROC uses p<=threshold; BH/BY rejection uses adjusted p<=q. Simulation FDR is mean family FDP, FDP=0 with no rejections. Invalid p are assigned 1 for BH/power only; type-I worst-case counts invalid as rejections. Missing computational results have separate present=false. Native numeric outputs with optimizer warnings remain numeric and flagged. Size-adjusted power uses five family folds and strict empirical cutoffs; achieved heldout null size is reported. These are descriptive operating points, not a repaired inferential procedure.","",
        "Replication: selected-set BH is applied among training candidates that have eligible valid heldout p; both conditional and all-training-candidate denominators are exported. Frozen-universe and eligible-universe BH values are also retained. Donor train/test sets and coverage filters are unchanged.","",
        "Effects: null score projection, native linear logit slope, spline coefficients and orientation weights have different meanings. Cross-family effect comparisons cannot be used as shared-unit bias/RMSE or sign replication. Raw ALT counts are unphased read-SNP observations. Pooled trajectory intervals use independent donors, not independent reads.",""]
    index=["# Figure-data index","", "No figures were rendered. Every family below can be reconstructed from the exported tables, without rereading source result chunks.","",
           "Primary panels: cohort/coverage → 54-scenario calibration of all 19 methods on identical counts (H slot = H_score_v1) plus independent fresh-count H validation (same 54 scenarios) → nominal and size-adjusted power → paired family comparisons on identical counts → real candidate/concordance → heldout/read robustness → recorded cost and failures.","",
           "Supplementary panels: every generator/coverage/effect/alpha, QQ/histograms/ROC/PR, own-generator exclusion, family FDP, optimizer/integration/Monte Carlo diagnostics, alternative q thresholds, native parameter/orientation distributions, all gene/donor trajectories, and explicit unavailable metrics.",""]
    for rec in ex.catalog:
        dictionary += ["## "+rec["table"],"",rec["description"],"",f"Rows: {rec['rows']}. Provenance: {rec['provenance']}. Figure uses: {rec['figures']}.","", "| Column | Stored type | Definition | Unit |","|---|---|---|---|"]
        dictionary += ["| "+" | ".join(str(c[k]).replace("|","/").replace("\n"," ") for k in ("name","dtype","definition","unit"))+" |" for c in rec["columns"]]
        dictionary.append("")
        index += [f"- `{rec['table']}.csv` / `.parquet`: {rec['figures']}."]
    (ex.out/"data_dictionary.md").write_text("\n".join(dictionary))
    (ex.out/"FIGURE_INDEX.md").write_text("\n".join(index)+"\n")
    (ex.out/"table_catalog.json").write_text(json.dumps(ex.catalog,indent=2))
    report=["# Cuomo v3 publication data report","",LABEL,"",
            "All 19 active variants (H = H_score_v1, evaluated on the identical saved seed-20261102 counts of the 54-scenario confirmation) and the independent fresh-count H validation of the same 54 scenarios are collected irrespective of gate status. Real comparisons use the active 19 variants on identical frozen genes. Superseded legacy H outputs were deleted. This report fits no models, simulates nothing and renders no figures. No post-hoc power/real-candidate table constitutes validation or superiority.","",
            "## Method comparison","",overview.drop(columns=["analysis_label"]).to_csv(index=False),"",
            "Detailed tables include Monte Carlo uncertainty, all invalid/missing outcomes, family-level data, matched method comparisons, raw diagnostic JSON, donor-heldout/read thinning, native coefficients, complete cohort/trajectory summaries and recorded costs. See data_dictionary.md, FIGURE_INDEX.md and table_catalog.json.","",
            "## Incomplete or unavailable","",pd.DataFrame(unavailable,columns=["metric","reason"]).to_csv(index=False),"",
            "Source errors and mismatched controls are retained in metadata/issues. Missing/not-run secondary variants remain explicit. No missing result is imputed as a successful fit; p=1 is used only for conservative multiplicity and non-discovery accounting.","",
            "## Interpretation","","Single observational study; pseudotime does not establish a causal regulator. Simulation methods include generators designed by us; show leave-own-generator-out/existing-generator subsets. Few heldout-eligible genes can limit replication. Candidate overlap is not accuracy. Recorded fit durations do not establish scaling superiority. Raw selected-SNP ALT fractions are not phased parental ASE.","",
            "## Reporting sources","","See provenance/cluster/PUBLICATION_REPORT_PLAN.md for verified 2019–2026 methodological and ASE literature used to design the figure-data coverage."]
    (ex.out/"REPORT_publication.md").write_text("\n".join(report)+"\n")
    versions={}
    for p in ("numpy","pandas","scipy","pyarrow"):
        try:versions[p]=importlib.metadata.version(p)
        except importlib.metadata.PackageNotFoundError:versions[p]="unavailable"
    gatepath="simulations/results/v3_calibration/confirmation/gate.json"
    original=ex.inputs.get(gatepath,{}).get("source_sha256")
    gate_unchanged=(not original or ((ex.root/gatepath).exists() and hashlib.sha256((ex.root/gatepath).read_bytes()).hexdigest()==original))
    hgpath="simulations/results/v3_H_score/confirmation/gate.json";hghash=ex.inputs.get(hgpath,{}).get("source_sha256")
    hgate_unchanged=(not hghash or ((ex.root/hgpath).exists() and hashlib.sha256((ex.root/hgpath).read_bytes()).hexdigest()==hghash))
    manifest=dict(schema_version=1,analysis_label=LABEL,generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        slurm_job_id=os.environ.get("SLURM_JOB_ID"),root=str(ex.root),elapsed_seconds=time.time()-ex.started,
        report_only=True,new_model_fits=0,new_simulations=0,new_figures=0,gate_filters_collection=False,gate_unchanged=gate_unchanged,H_gate_unchanged=hgate_unchanged,
        source_file_count=len(ex.inputs),tables=len(ex.catalog),source_manifest="provenance/source_files.parquet",
        catalog="table_catalog.json",versions=versions,python=platform.python_version(),bootstrap_replicates=ex.bootstrap,bootstrap_seed=SEED,
        input_jobs=ex.reg.get("all_jobs",[]),source_hash=ex.reg.get("source"),fast_jo_revision=ex.jo,H_score_revision=ex.hreg,
        issues=len(ex.issues),reproduction_controls_pass=all(x["match"] for x in controls),
        collection_finished=True,statistically_validated=False,
        output_files=[dict(path=str(p.relative_to(ex.out)),bytes=p.stat().st_size) for p in sorted(ex.out.rglob("*")) if p.is_file() and p.name!="manifest.json"])
    tmp=ex.out/"manifest.json.tmp";tmp.write_text(json.dumps(manifest,indent=2,default=str));os.replace(tmp,ex.out/"manifest.json")
    # A concurrent gate update is recorded; it must not suppress any reporting.
    print("REPORT COMPLETE",clean_json({k:manifest[k] for k in ("tables","source_file_count","issues","elapsed_seconds","reproduction_controls_pass")}),flush=True)


def inventory(root):
    root=Path(root);out=[]
    for benchmark in ("pseudotime","day0_day3"):
      base=root/("benchmarks/results/cuomo_pseudotime" if benchmark=="pseudotime" else "benchmarks/results/cuomo_day0_day3_v3")
      for view in VIEWS:
       dest=base if view=="full" else base/"sensitivity"/view
       for m in METHODS+(H_SCORE,):
        path=dest/("models" if m in MODELS or m==H_SCORE else "baselines")/m
        chunks=sorted(path.glob("chunk_*.json"));sample={}
        if chunks:
            obj=json.loads(chunks[0].read_text());sample=dict(chunk_rows=len(obj.get("rows",[])),columns=sorted({k for r in obj.get("rows",[]) for k in r}))
        entry=dict(method=m,benchmark=benchmark,view=view,chunks=len(chunks),path=str(path.relative_to(root)),sample=sample)
        if benchmark=="day0_day3" and m in VARIANTS:
            short={"airpart_day":"airpart","daesc_bb_linear":"daesc_bb","daesc_mix_linear":"daesc_mix","scdali_linear":"scdali"}.get(m)
            legacy=root/("benchmarks/results/cuomo_day0_day3/all" if view=="full" else "benchmarks/results/cuomo_sensitivity/"+view)
            if short and (legacy/(short+".csv")).exists():
                t=pd.read_csv(legacy/(short+".csv"));entry.update(legacy_csv=str((legacy/(short+".csv")).relative_to(root)),legacy_rows=len(t),legacy_columns=t.columns.tolist())
        out.append(entry)
    h=[]
    for spec in h_strata():
        path=root/"simulations/results/v3_H_score/confirmation"/f"stratum_{spec['stratum_index']:03d}"
        chunks=sorted(path.glob("chunk_*.json"));sample={}
        if chunks:
            z=json.loads(chunks[0].read_text());sample=dict(columns=sorted({k for r in z.get("rows",[]) for k in r}),provenance=z.get("provenance",{}))
        h.append(dict(**spec,chunks=len(chunks),expected_chunks=100,path=str(path.relative_to(root)),sample=sample))
    print(json.dumps(dict(snapshot_utc=dt.datetime.now(dt.timezone.utc).isoformat(),real=out,H_score_strata=h),indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,default=CODE_ROOT)
    p.add_argument("--inventory-only",action="store_true");p.add_argument("--check-environment",action="store_true")
    p.add_argument("--bootstrap",type=int,default=2000)
    args=p.parse_args()
    import pyarrow
    allocated=max(1,min(4,int(os.environ.get("SLURM_CPUS_PER_TASK","1"))))
    pyarrow.set_cpu_count(allocated);pyarrow.set_io_thread_count(allocated)
    if args.check_environment:
        print("REPORT_ENV",sys.version,pyarrow.__version__,"arrow_cpus",pyarrow.cpu_count());return
    if args.inventory_only:inventory(args.root);return
    if args.bootstrap!=2000:raise ValueError("Production report uses fixed 2000 family-bootstrap replicates")
    out=args.root/"benchmarks/results/v3_publication";out.mkdir(parents=True,exist_ok=True)
    import fcntl
    with (out/"report.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        # A failed/incomplete prior report cannot masquerade as a current completed run.
        (out/"manifest.json").unlink(missing_ok=True)
        ex=Exporter(args.root,out,args.bootstrap)
        try:
            metadata_report(ex);simulation_report(ex);h_score_report(ex);simulation_native_report(ex)
            real_report(ex);cohort_report(ex);h_nuisance_profiles(ex);artifact_report(ex);finalize(ex)
        except Exception as exc:
            (out/"FAILED.json").write_text(clean_json(dict(error=repr(exc),time_utc=dt.datetime.now(dt.timezone.utc).isoformat(),analysis_label=LABEL)))
            raise
        (out/"FAILED.json").unlink(missing_ok=True)


if __name__=="__main__":main()
