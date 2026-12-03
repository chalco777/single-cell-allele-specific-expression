"""Twelve standalone mean-ASE score competitors; nonregular calibration is explicit."""
from dataclasses import replace
import time
import numpy as np
from scipy.special import logsumexp
from scipy.stats import rankdata
from . import MODELS
from .null import MarginalNull
from .features import spline,center,build_designs,eb_prior
from .persistence import atomic,fingerprint

def donor_center(z,ids,w):
    out=np.array(z,float,copy=True)
    if out.ndim==1:out=out[:,None]
    for i in np.unique(ids):
        q=ids==i;out[q]-=np.average(out[q],axis=0,weights=w[q])
    norms=np.sqrt(np.sum(w[:,None]*out*out,axis=0));keep=norms>1e-8
    return out[:,keep]/norms[keep]

def score_parts(null,z):
    z=donor_center(z,null.ids,null.info);d=null.d
    if z.shape[1]==0:return np.array([0.,0.,0.]),np.zeros(null.nd),np.zeros(null.nd)
    # Exact posterior moments for latent-intercept directional and variance scores.
    us=[];vs=[];infos=[]
    for i in range(null.nd):
        idx=null.ids==i;zi=z[idx];w=null.weights[i];post=null.post[i]
        uq=zi.T@(null.sg[idx]*w)
        hq=(zi*zi).T@(null.hg[idx]*w)
        ui=uq@post
        vdiag=(uq*uq+hq)@post
        us.append(ui);vs.append(vdiag);infos.append(np.sum(null.info[idx,None]*zi*zi,axis=0))
    us=np.array(us);vs=np.array(vs);infos=np.maximum(np.array(infos),1e-8)
    fixed=float(np.sum(us.sum(axis=0)**2/np.maximum(infos.sum(axis=0),1e-8)))
    symmetric=float(np.sum(vs/np.sqrt(2*np.maximum(infos**2,1e-8))))
    heterogeneous=float(np.sum(vs[:,0]/np.sqrt(2*infos[:,0]**2)))
    return np.array([fixed,symmetric,heterogeneous]),us[:,0],infos[:,0]

def raw_stat(null,model,t,z,artifact):
    core,u,info=score_parts(null,z)
    if model=="M":
        # Preserve learned feature scales; per-column normalization would erase theta.
        zz=np.asarray(z,float).copy()
        for i in range(null.nd):
            keep=null.ids==i;zz[keep]-=np.average(zz[keep],axis=0,weights=null.info[keep])
        weighted_u=zz.T@null.residual
        return np.array([float(weighted_u@weighted_u),core[1]])
    if model=="B":
        # Local Gaussian spike/slab score; fixed variance grid, no inferred pi under H0.
        vals=[]
        for v in (.1,.5,2.):
            logratio=-.5*np.log1p(v*info)+.5*v*u*u/(1+v*info)
            vals.append(float(np.sum(np.expm1(np.clip(logratio,-50,30)))))
        return np.r_[core,vals]
    if model=="D":
        # Each shape is a prelearned alternative; choose within resampling.
        return np.array([score_parts(null,z[:,k:k+1])[0][0] for k in range(z.shape[1])]+[core[1]])
    if model=="J":
        # Haar tree of dyadic adjacent windows; active-child bonuses are recomputed.
        values=[]
        for level in range(4):
            width=16//2**level
            for start in range(0,16,width):
                mid=start+width//2
                zz=z[:,start:mid].sum(axis=1)-z[:,mid:start+width].sum(axis=1)
                values.append(score_parts(null,zz[:,None])[0][0])
        tree=np.asarray(values)
        paths=[tree[0]]
        for k in range(1,len(tree)):paths.append(tree[k]+.25*tree[(k-1)//2])
        return np.r_[np.max(paths),np.sum(np.maximum(tree-2.,0.)),core[1]]
    if model=="N":
        # TV-penalized local quadratic score fit. Coordinate proximal iterations, not exact BB alternative.
        zz=donor_center(z,null.ids,null.info)
        if zz.shape[1]<2:return core
        u0=zz.T@null.residual;h=zz.T@(null.info[:,None]*zz)+np.eye(zz.shape[1])*1e-6
        eig=max(np.linalg.eigvalsh(h).max(),1e-6);vals=[]
        for lam in (.5,2.,8.):
            beta=np.zeros(len(u0))
            # ADMM solves the actual convex fused-lasso local quadratic problem.
            diff=np.diff(np.eye(len(u0)),axis=0)
            inv=np.linalg.inv(h+diff.T@diff)
            split=np.zeros(len(u0)-1);dual=split.copy()
            for _ in range(500):
                beta=inv@(u0+diff.T@(split-dual))
                db=diff@beta;old=split.copy()
                split=np.sign(db+dual)*np.maximum(np.abs(db+dual)-lam,0)
                dual+=db-split
                if np.max(np.abs(db-split))<1e-7 and np.max(np.abs(split-old))<1e-7:break
            gain=2*u0@beta-beta@h@beta-2*lam*np.abs(np.diff(beta)).sum()
            vals.append(float(gain))
        return np.r_[vals,core[1]]
    if model=="O":
        linear=score_parts(null,t[:,None])[0][0]
        smooth=score_parts(null,spline(t))[0][0]
        features=np.column_stack([np.sin(np.pi*k*t) for k in range(1,9)]+[np.cos(np.pi*k*t) for k in range(1,9)])
        kernel=score_parts(null,features)[0][0]
        return np.array([linear,smooth,kernel,core[2]])
    return core

def empirical_p(values,model):
    a=np.asarray(values,float)
    if a.ndim==1:a=a[:,None]
    # Symmetric rank transform uses observed+all resamples equally: permutation-equivariant selection.
    p=np.column_stack([(len(a)+1-rankdata(a[:,k],method="min"))/len(a) for k in range(a.shape[1])])
    p=np.clip(p,1/len(a),1.)
    if model=="O":
        p=np.minimum(p,1-1e-12);combined=np.tan(np.pi*(.5-p)).mean(axis=1)
    else:combined=(-np.log(p)).max(axis=1)
    return float(np.count_nonzero(combined>=combined[0]-1e-12)/len(combined)),p[0].tolist(),combined

def fit(gene_input,model,artifact,*,resamples=199,seed=20261101,permutation_states=None,resampling="permutation",checkpoint=None,engine="auto",pilot_draws=32,h=20):
    from scipy.stats import norm
    from .inference import analytic_score,bc_terminal
    import json
    from pathlib import Path
    began=time.perf_counter();d=gene_input;null_seconds=0.
    if model not in MODELS:raise ValueError(model)
    try:
        prior=eb_prior(artifact["pilots"],float(np.mean(d.n)))
        if model=="I":prior.update(endpoint_mean=artifact["endpoint_mean"],endpoint_variance=artifact["endpoint_variance"])
        dyn=np.interp(d.state,np.linspace(0,1,len(artifact["dispersion"])),artifact["dispersion"]) if model=="H" else None
        weights=None
        if model=="F":
            key=str(d.chromosome)+":"+str(d.position//10000000)
            if key not in artifact.get("segment_weights",{}):raise ValueError("No target-block-excluded segment-HMM weights")
            weights=np.array([artifact["segment_weights"][key][str(i)] for i in np.unique(d.donor)])
        start=time.perf_counter();null=MarginalNull(d,prior,endpoint=model=="I",dynamic=dyn,donor_weights=weights).fit();null_seconds=time.perf_counter()-start
        if not null.diagnostics["success"]:return dict(gene_id=d.gene_id,pvalue=None,effect=None,status="invalid_null",seconds=time.perf_counter()-began,diagnostics=dict(null=null.diagnostics,null_seconds=null_seconds))
        if model=="H" and resampling=="permutation":raise ValueError("H requires conditional null resampling")
        t,z=build_designs(d,model,artifact);analytic=None;analytic_seconds=0.
        if model in ("A","E","M","H") and engine in ("auto","analytic","benchmark"):
            start=time.perf_counter()
            try:analytic=analytic_score(null,z,model)
            except Exception as e:analytic={"pvalue":None,"error":repr(e),"status":"unavailable"}
            analytic_seconds=time.perf_counter()-start
            if analytic["pvalue"] is not None and engine in ("auto","analytic"):
                return dict(gene_id=d.gene_id,pvalue=analytic["pvalue"],effect=None,status="requires_calibration",seconds=time.perf_counter()-began,
                    diagnostics=dict(null=null.diagnostics,null_seconds=null_seconds,analytic=analytic,analytic_seconds=analytic_seconds,
                    route="analytic_candidate",resamples=0,pilot_resamples=0,resample_seconds=0.,p_floor=0.,artifact_hash=fingerprint(artifact)))
            if engine=="analytic":raise ArithmeticError("Analytic reference unavailable: "+str(analytic))
        timing_comparison={}
        if engine=="benchmark":
            timing_rng=np.random.default_rng((seed+51637)%(2**32-1))
            for scheme in ("parametric_fixed","parametric"):
                costs=[];failures=0
                for trial in range(3):
                    start=time.perf_counter();dd=replace(d,y=null.simulate(timing_rng))
                    nn=MarginalNull(dd,prior,endpoint=model=="I",dynamic=dyn,donor_weights=weights)
                    nn=nn.condition(null.theta) if scheme=="parametric_fixed" else nn.fit()
                    if not nn.diagnostics["success"]:failures+=1
                    tt,zz=build_designs(dd,model,artifact);raw_stat(nn,model,tt,zz,artifact)
                    costs.append(time.perf_counter()-start)
                timing_comparison[scheme]=dict(seconds_per_resample=float(np.mean(costs)),trials=3,failures=failures)
        if engine=="benchmark" and model in ("A","E","M","H"):
            # Analytic-first timing pass: measured fallback costs, no redundant long tail simulation.
            available=analytic is not None and analytic.get("pvalue") is not None
            diag=dict(null=null.diagnostics,null_seconds=null_seconds,analytic=analytic,analytic_seconds=analytic_seconds,
                route="analytic_candidate" if available else "analytic_unavailable",resamples=0,maximum_resamples=resamples,
                pilot_resamples=0,pilot_seconds=0.,resample_seconds=0.,seconds_per_resample=timing_comparison["parametric" if model=="H" else "parametric_fixed"]["seconds_per_resample"],
                p_floor=0.,stopping="analytic_candidate" if available else "unavailable",
                timing_comparison=timing_comparison,artifact_hash=fingerprint(artifact),
                sequential_fallback_median=None,secondary_reason="Fallback cost measured; sequential stopping count not measured in analytic timing pass")
            return dict(gene_id=d.gene_id,pvalue=analytic.get("pvalue") if available else None,effect=None,
                status="development_only" if available else "analytic_unavailable",seconds=time.perf_counter()-began,diagnostics=diag)
        observed=raw_stat(null,model,t,z,artifact);rng=np.random.default_rng(seed);pilot_rng=np.random.default_rng((seed+17713)%(2**32-1))
        cfg=fingerprint(dict(model=model,maximum=resamples,h=h,pilot=pilot_draws,seed=seed,resampling=resampling,engine=engine,
            gene=d.gene_id,y=d.y,n=d.n,state=d.state,capture=d.capture,donor=d.donor,artifact=artifact))
        old=None
        if checkpoint is not None and Path(checkpoint).exists():
            old=json.loads(Path(checkpoint).read_text())
            if old["config"]!=cfg:raise ValueError("Sequential checkpoint provenance changed")
        def draw(rng,index,pilot=False):
            if resampling in ("parametric","parametric_fixed"):
                dd=replace(d,y=null.simulate(rng))
                nn=MarginalNull(dd,prior,endpoint=model=="I",dynamic=dyn,donor_weights=weights)
                nn=nn.fit() if resampling=="parametric" else nn.condition(null.theta)
                if not nn.diagnostics["success"]:raise ArithmeticError("Invalid null resample "+str(index))
                tt,zz=build_designs(dd,model,artifact);return raw_stat(nn,model,tt,zz,artifact)
            if permutation_states is not None:
                # Negative independent namespace for pilots, not sequential tail draws.
                states=permutation_states[-index-1000001 if pilot else index]
                tt,zz=build_designs(replace(d,state=np.asarray(states)),model,artifact)
            else:
                perm=np.arange(len(t))
                for i in np.unique(d.donor):
                    ii=np.flatnonzero(d.donor==i);perm[ii]=rng.permutation(ii)
                tt=t[perm];zz=z[perm]
            return raw_stat(null,model,tt,zz,artifact)
        pilot_seconds=0.
        if old is None:
            start=time.perf_counter();pilot=np.asarray([draw(pilot_rng,k,True) for k in range(pilot_draws)]);pilot_seconds=time.perf_counter()-start
            mu=np.mean(pilot,axis=0);sd=np.maximum(np.std(pilot,axis=0,ddof=1),1e-8)
            draws=0;exceed=0;resample_seconds=0.
        else:
            mu=np.array(old["center"]);sd=np.array(old["scale"]);draws=old["draws"];exceed=old["exceedances"]
            rng.bit_generator.state=old["rng_state"];pilot_seconds=old["pilot_seconds"];resample_seconds=old["resample_seconds"]
        def scalar(v):
            vv=(np.asarray(v)-mu)/sd
            if model!="O":return float(np.max(vv))
            pp=np.maximum(norm.sf(vv),1e-300)
            with np.errstate(divide="ignore",invalid="ignore"):
                cauchy=np.where(pp<1e-8,1/(np.pi*pp),np.tan(np.pi*(.5-np.minimum(pp,1-1e-12))))
            return float(np.mean(cauchy))
        target=scalar(observed)
        while draws<resamples and exceed<h:
            start=time.perf_counter();v=draw(rng,draws);elapsed=time.perf_counter()-start
            if not np.isfinite(v).all():raise ArithmeticError("Nonfinite sequential statistic")
            exceed+=int(scalar(v)>=target-1e-12);draws+=1;resample_seconds+=elapsed
            if checkpoint is not None and (draws%25==0 or exceed>=h or draws==resamples):
                atomic(checkpoint,dict(config=cfg,center=mu,scale=sd,draws=draws,exceedances=exceed,rng_state=rng.bit_generator.state,
                    pilot_seconds=pilot_seconds,resample_seconds=resample_seconds))
        pv=bc_terminal(exceed,draws,resamples,h)
        # Null-only score effect is descriptive, not an alternative MLE or inferred penetrance.
        zz=donor_center(t[:,None],null.ids,null.info);effect=float((zz.T@null.residual)[0]) if zz.shape[1] else None
        diagnostics=dict(null=null.diagnostics,null_seconds=null_seconds,resamples=draws,maximum_resamples=resamples,pilot_resamples=pilot_draws,
            resample_seconds=resample_seconds,pilot_seconds=pilot_seconds,seconds_per_resample=resample_seconds/max(draws,1),
            p_floor=1/(resamples+1),resampling=resampling,route="Besag-Clifford",h=h,exceedances=exceed,
            stopping="h_exceedances" if draws<resamples else "precision_cap",analytic=analytic,analytic_seconds=analytic_seconds,
            timing_comparison=timing_comparison,artifact_hash=fingerprint(artifact),approximation="integrated local score; pilot-frozen selection/ACAT; ADMM TV",
            penetrance=None,lfdr=None,secondary_reason="not identified by null-only primary fit")
        return dict(gene_id=d.gene_id,pvalue=pv,effect=effect,status="development_only" if resamples<9999 else "requires_calibration",
            seconds=time.perf_counter()-began,diagnostics=diagnostics)
    except Exception as e:
        return dict(gene_id=d.gene_id,pvalue=None,effect=None,status="error",seconds=time.perf_counter()-began,diagnostics={"error":repr(e),"null_seconds":null_seconds})
