"""H score-bootstrap revision: one observed dynamic-dispersion null fit, no refits in draws.

The bootstrap is an asymptotic clustered-score approximation, not an exact
conditional count bootstrap. Interpretation requires its own confirmation gate.
"""
import hashlib, time
from pathlib import Path
import numpy as np
from .null import MarginalNull
from .features import eb_prior, build_designs
from .models import donor_center
from .persistence import fingerprint
REVISION="H-dynamic-dispersion-cluster-score-v1"
MAX_GENE_SECONDS=180
CONFIRMATION_SEED=20261104
REAL_DRAWS=99999
CAL_DRAWS=9999

def revision_hash():
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

def _moments(null, theta, z):
    _,post,b,sg,hg,sk,_=null.posterior(theta)
    target=[];nuisance=[]
    for i in range(null.nd):
        keep=null.ids==i;zz=z[keep];pp=post[i];gg=sg[keep]
        u=zz.T@gg
        mean=u@pp
        # Exact marginal variance-component derivative at random-slope variance=0.
        v=.5*((u[0]*u[0]+(zz[:,0]*zz[:,0])@hg[keep])@pp)
        target.append(np.r_[mean,v])
        nuisance.append([
            float(gg.sum(axis=0)@pp),
            float(sk[keep].sum(axis=0)@pp),
            float(((b[i]/np.exp(theta[2]))**2-1)@pp),
            float((null.dynamic[keep]@sk[keep])@pp)])
    return np.asarray(target),np.asarray(nuisance)

def _penalty_gradient(null, theta):
    g=np.zeros(4)
    if null.prior is not None:
        err=np.array([theta[1],2*theta[2]])-np.asarray(null.prior["mean"])
        var=np.asarray(null.prior["variance"])
        g[1]=err[0]/var[0];g[2]=2*err[1]/var[1]
    g[3]=theta[3]/4
    return g

def orthogonal_scores(null, z):
    # Rank reduction retains all identifiable mean-state directions; linear first
    # remains the random-slope direction used by the original H omnibus.
    zz=donor_center(z,null.ids,null.info)
    if zz.shape[1]==0:raise ArithmeticError("No within-donor state contrast")
    _,s,v=np.linalg.svd(zz,full_matrices=False)
    rank=int(np.sum(s>max(s[0]*1e-8,1e-12)))
    if not rank:raise ArithmeticError("State design has rank zero")
    # Keep the original linear direction for the variance component while mean
    # contrasts may be collinear (notably day0/day3).
    target,nuisance=_moments(null,null.theta,zz)
    mean_rotation=v[:rank].T
    target=np.column_stack([target[:,:-1]@mean_rotation,target[:,-1]])
    q=target.shape[1];cross=np.empty((q,4));bread=np.empty((4,4))
    for k in range(4):
        step=1e-4*max(1.,abs(float(null.theta[k])))
        hi=null.theta.copy();lo=null.theta.copy()
        hi[k]+=step;lo[k]-=step
        th,nh=_moments(null,hi,zz);tl,nl=_moments(null,lo,zz)
        dh=np.column_stack([th[:,:-1]@mean_rotation,th[:,-1]])
        dl=np.column_stack([tl[:,:-1]@mean_rotation,tl[:,-1]])
        cross[:,k]=-(dh-dl).sum(axis=0)/(2*step)
        bread[:,k]=(-(nh-nl).sum(axis=0)+_penalty_gradient(null,hi)-_penalty_gradient(null,lo))/(2*step)
    bread=(bread+bread.T)/2
    # Constrained nuisance coordinates at an active box face are held at that
    # face in the local linearization; the nonregular approximation is gated.
    free=[k for k,(a,b) in enumerate(null.bounds)
          if null.theta[k]>a+1e-5 and null.theta[k]<b-1e-5]
    if not free:raise ArithmeticError("No free nuisance directions")
    hh=bread[np.ix_(free,free)]
    eig=np.linalg.eigvalsh(hh)
    if eig.min()<=max(np.abs(eig).max()*1e-8,1e-8):
        raise ArithmeticError("Nuisance sensitivity is nonpositive or singular")
    projection=np.linalg.solve(hh,cross[:,free].T).T
    efficient=target-nuisance[:,free]@projection.T
    if not np.isfinite(efficient).all():raise ArithmeticError("Nonfinite efficient scores")
    return efficient,dict(state_rank=rank,free_nuisance=free,
        active_nuisance=[k for k in range(4) if k not in free],
        nuisance_eigenvalues=eig.tolist(),projection=projection.tolist(),
        dynamic_lambda=float(null.theta[-1]))

def _statistic(sums, variance):
    standardized=sums/np.sqrt(np.maximum(variance,1e-30))
    return np.maximum(np.max(np.abs(standardized[...,:-1]),axis=-1),
                      np.maximum(standardized[...,-1],0.))

def multiplier_test(scores, *, draws, seed, batch=2048):
    scores=np.asarray(scores,float)
    donors,q=scores.shape
    if donors<10:raise ArithmeticError("Fewer than ten independent donors")
    if q<2 or not np.isfinite(scores).all():raise ArithmeticError("Invalid donor scores")
    centered=scores-scores.mean(axis=0)
    ss=np.sum(centered*centered,axis=0)
    if np.any(ss<=1e-20):raise ArithmeticError("Unidentified score variance")
    correction=donors/(donors-1)
    target=float(_statistic(scores.sum(axis=0),correction*ss))
    if draws<1:raise ValueError("At least one bootstrap draw is required")
    rng=np.random.default_rng(seed)
    root5=np.sqrt(5.);low=(1-root5)/2;high=(1+root5)/2
    prob=(root5+1)/(2*root5)
    exceed=0
    for start in range(0,draws,batch):
        size=min(batch,draws-start)
        # One multiplier per biological donor, shared across all components.
        weights=np.where(rng.random((size,donors))<prob,low,high)
        # Restricted-null scores are NOT centered before perturbation. Covariances
        # are centered after perturbation, as in the score-cluster LM bootstrap.
        sums=weights@scores
        var=correction*((weights*weights)@(scores*scores)-sums*sums/donors)
        boot=_statistic(sums,var)
        if not np.isfinite(boot).all():raise ArithmeticError("Nonfinite multiplier statistic")
        exceed+=int(np.sum(boot>=target-1e-12))
    p=(1+exceed)/(draws+1)
    from scipy.stats import beta
    interval=[0. if exceed==0 else float(beta.ppf(.025,exceed,draws-exceed+1)),
              1. if exceed==draws else float(beta.ppf(.975,exceed+1,draws-exceed))]
    return dict(pvalue=p,statistic=target,exceedances=exceed,draws=draws,
        monte_carlo_interval=interval,donors=donors,components=q,
        multiplier="Mammen donor-cluster weights",studentized=True,p_floor=1/(draws+1))

def fit(d, artifact, *, draws=REAL_DRAWS, seed=20261104, null_hint=None):
    began=time.perf_counter();null=None
    try:
        prior=eb_prior(artifact["pilots"],float(np.mean(d.n)))
        dyn=np.interp(d.state,np.linspace(0,1,len(artifact["dispersion"])),artifact["dispersion"])
        null=MarginalNull(d,prior,dynamic=dyn)
        hint=null_hint or {}
        reused=bool(hint.get("success") and len(hint.get("theta",[]))==4
                    and hint.get("prior")==prior and hint.get("gradient_max",1)<=.01)
        if reused:
            from numpy.polynomial.hermite import hermgauss
            null.nodes=int(hint.get("nodes",15))
            z,w=hermgauss(null.nodes);null.z=z*np.sqrt(2);null.lw=np.log(w/np.sqrt(np.pi))
            null.condition(np.asarray(hint["theta"],float))
            if not null.diagnostics["success"]:raise ArithmeticError("Reused observed null integration failed")
            # This reuses an observed-data fit, never a null fit from simulated data.
            null.diagnostics={**hint,"reused_observed_null":True}
        else:null.fit()
        if not null.diagnostics["success"]:
            return dict(gene_id=d.gene_id,pvalue=None,effect=None,status="invalid_null",
                        seconds=time.perf_counter()-began,diagnostics=dict(null=null.diagnostics,revision=REVISION))
        _,z=build_designs(d,"H",artifact)
        scores,info=orthogonal_scores(null,z)
        tested=multiplier_test(scores,draws=draws,seed=seed)
        return dict(gene_id=d.gene_id,pvalue=tested["pvalue"],effect=None,
            status="requires_H_score_calibration",seconds=time.perf_counter()-began,
            diagnostics=dict(null=null.diagnostics,revision=REVISION,route="donor_score_bootstrap",
                test=tested,orthogonalization=info,resamples=draws,maximum_resamples=draws,
                parametric_count_draws=0,bootstrap_null_refits=0,observed_null_reused=reused,
                artifact_hash=fingerprint(artifact),
                approximation="Cluster-score linearization with nuisance projection; finite-donor calibration required"))
    except Exception as exc:
        return dict(gene_id=d.gene_id,pvalue=None,effect=None,status="unavailable",
            seconds=time.perf_counter()-began,diagnostics=dict(error=repr(exc),revision=REVISION,
                null=getattr(null,"diagnostics",None),bootstrap_null_refits=0))
