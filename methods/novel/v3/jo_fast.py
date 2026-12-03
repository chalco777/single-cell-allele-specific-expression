"""Prospectively registered analytic J/O revision; legacy v3 source is untouched."""
import time
from pathlib import Path
import numpy as np
from scipy.optimize._numdiff import approx_derivative
from scipy.stats import chi2
from scipy.special import expit
from .null import MarginalNull
from .features import eb_prior
from .inference import mixture_sf
from .persistence import fingerprint,digest

REVISION="JO_FAST_20261102_R2"
ROOT=Path(__file__).resolve().parents[3]

def revision_hash():
    return fingerprint({p:digest(ROOT/p) for p in (
        "methods/novel/v3/jo_fast.py","cluster/v3_jo_runner.py","benchmarks/PROTOCOL_v3_JO_FAST.md")})

def cauchy_combine(pvalues,weights=None):
    p=np.asarray(pvalues,dtype=np.longdouble)
    w=np.full(len(p),1/len(p),dtype=np.longdouble) if weights is None else np.asarray(weights,dtype=np.longdouble)
    if np.any(~np.isfinite(p)) or np.any((p<0)|(p>1)) or np.any(w<=0) or not np.isclose(w.sum(),1):raise ValueError("Invalid ACAT inputs")
    tiny=np.longdouble(np.finfo(float).tiny);p=np.clip(p,tiny,1-np.finfo(np.longdouble).eps)
    vals=np.empty(len(p),dtype=np.longdouble)
    small=p<1e-8;large=(1-p)<1e-8;middle=~(small|large)
    vals[small]=1/(np.longdouble(np.pi)*p[small]);vals[large]=-1/(np.longdouble(np.pi)*(1-p[large]))
    vals[middle]=1/np.tan(np.longdouble(np.pi)*p[middle])
    t=np.sum(w*vals)
    return float(np.clip(np.arctan2(np.longdouble(1),t)/np.longdouble(np.pi),tiny,1))

def haar_dictionary(t):
    bins=np.minimum(15,np.maximum(0,(np.clip(t,0,1)*16).astype(int)))
    basis=[];paths=[];weights=[];nodes=[]
    for level in range(4):
        width=16//(2**level)
        for start in range(0,16,width):
            v=np.zeros(16);v[start:start+width//2]=1;v[start+width//2:start+width]=-1
            index=len(basis);parent=(index-1)//2 if index else None
            path=([index] if parent is None else paths[parent]+[index])
            basis.append(v);paths.append(path);weights.append(1/(4*2**level));nodes.append(dict(level=level,start=start,width=width))
    return np.asarray(basis).T[bins],paths,np.asarray(weights),nodes

def omnibus_dictionary(t):
    t=np.asarray(t)
    return np.column_stack([t,t*t,t*t*t]+[fn(np.pi*k*t) for k in range(1,9) for fn in (np.sin,np.cos)])

def nuisance_gradient(null,theta,post,b,sg,sk):
    cw=post[null.ids]*null.weights[null.ids,None]
    g=np.array([np.sum(cw*sg),np.sum(cw*sk),np.sum(post*((b/np.exp(theta[2]))**2-1))])
    if null.prior is not None:
        err=np.array([theta[1],2*theta[2]])-np.asarray(null.prior['mean'])
        var=np.asarray(null.prior['variance']);g[1]-=err[0]/var[0];g[2]-=2*err[1]/var[1]
    return -g

def efficient_moments(null,z):
    """One state dictionary and six nuisance evaluations; no cell x cell matrices."""
    z=np.asarray(z,float).copy()
    groups=[np.flatnonzero(null.ids==i) for i in range(null.nd)]
    for ix in groups:z[ix]-=np.average(z[ix],axis=0,weights=null.info[ix])
    def evaluate(theta,base=False):
        if base:post,b,sg,hg,sk=null.post,null.b,null.sg,null.hg,None
        else:_,post,b,sg,hg,sk,_=null.posterior(theta)
        us=[];js=[]
        for i,ix in enumerate(groups):
            zi=z[ix];s=zi.T@(sg[ix]*null.weights[i]);u=s@post[i]
            if base:
                cov=(s*post[i])@s.T-np.outer(u,u)
                h=zi.T@(zi*np.sum(hg[ix]*post[i],axis=1)[:,None]*null.weights[i])
                js.append(-h-cov)
            us.append(u)
        us=np.asarray(us)
        if base:return us,np.asarray(js)
        return np.r_[us.ravel(),nuisance_gradient(null,theta,post,b,sg,sk)]
    us,js=evaluate(null.theta,True);p=z.shape[1]
    derivatives=approx_derivative(evaluate,null.theta,method='3-point')
    cross=-derivatives[:null.nd*p].reshape(null.nd,p,-1)
    hess=derivatives[null.nd*p:];hess=(hess+hess.T)/2
    if not np.isfinite(hess).all() or np.linalg.eigvalsh(hess).min()<=1e-7:raise ArithmeticError('Nonpositive nuisance information')
    inv=np.linalg.inv(hess);c=cross.sum(axis=0)
    covariance=js.sum(axis=0)-c@inv@c.T;covariance=(covariance+covariance.T)/2
    return dict(u=us.sum(axis=0),donor_u=us,donor_j=js,cross=cross,nuisance_inverse=inv,covariance=covariance)

def conditional_quasi_moments(null,z):
    """Positive posterior-averaged BB information; donor mean orthogonal quasi-score."""
    z=np.asarray(z,float).copy();d=null.d
    mu=expit(null.theta[0]+null.b)
    m=np.sum(null.post*mu,axis=1)
    variance_factor=np.sum(null.post*mu*(1-mu),axis=1)
    rho=1/(np.exp(null.theta[1])+1)
    phi=1+(d.n-1)*rho
    w=d.n*variance_factor[null.ids]/phi
    residual=(d.y-d.n*m[null.ids])/phi
    us=[];js=[]
    for i in range(null.nd):
        ix=np.flatnonzero(null.ids==i);zi=z[ix]
        if w[ix].sum()<=0:raise ArithmeticError('No donor quasi-information')
        zi=zi-np.average(zi,axis=0,weights=w[ix])
        us.append(zi.T@residual[ix]);js.append(zi.T@(w[ix,None]*zi))
    us=np.asarray(us);js=np.asarray(js)
    return dict(u=us.sum(axis=0),donor_u=us,donor_j=js,cross=np.zeros((null.nd,z.shape[1],1)),
        nuisance_inverse=np.zeros((1,1)),covariance=js.sum(axis=0))

def positive_eigenvalues(cov):
    cov=(np.asarray(cov)+np.asarray(cov).T)/2
    if not np.isfinite(cov).all():raise ArithmeticError('Nonfinite score covariance')
    eig,vec=np.linalg.eigh(cov);tol=max(np.max(np.abs(eig),initial=0)*1e-6,1e-8)
    if np.min(eig,initial=0)<-tol:raise ArithmeticError('Nonpositive efficient score information')
    keep=eig>tol
    return eig[keep],vec[:,keep]

def mean_pvalue(u,cov):
    eig,vec=positive_eigenvalues(cov)
    if not len(eig):return 1. if np.linalg.norm(u)<1e-7 else None
    return float(max(np.finfo(float).tiny,chi2.sf(np.sum((vec.T@u)**2/eig),len(eig))))

def quadratic_pvalue(u,cov):
    eig,_=positive_eigenvalues(cov)
    if not len(eig):return 1. if np.linalg.norm(u)<1e-7 else None
    # A positive integration absolute tolerance is retained, as in legacy analytic inference.
    value=mixture_sf(float(np.asarray(u)@np.asarray(u)),eig)
    if value is None:raise ArithmeticError('Unidentified mixture tail')
    return float(max(np.finfo(float).tiny,value))

def heterogeneous_pvalue(mom,k):
    c=mom['cross'][:,k,:]
    cov=np.diag(mom['donor_j'][:,k,k])-c@mom['nuisance_inverse']@c.T
    return quadratic_pvalue(mom['donor_u'][:,k],cov)

def j_test(mom,paths,weights,nodes):
    pv=[];details=[]
    for k,path in enumerate(paths):
        ix=np.asarray(path);pmean=mean_pvalue(mom['u'][ix],mom['covariance'][np.ix_(ix,ix)])
        phet=heterogeneous_pvalue(mom,k)
        if pmean is None or phet is None:raise ArithmeticError('Unidentified tree node')
        p=min(1.,2*min(pmean,phet));pv.append(p)
        details.append(dict(**nodes[k],path=path,weight=float(weights[k]),mean_pvalue=pmean,heterogeneous_pvalue=phet,pvalue=p))
    return float(min(1.,np.min(np.asarray(pv)/weights))),dict(nodes=details,correction='prespecified level-balanced weighted Bonferroni',tree_levels=4)

def o_test(mom):
    u=mom['u'];v=mom['covariance'];ix=np.arange(3);kernel=np.arange(3,19)
    pp=[mean_pvalue(u[:1],v[:1,:1]),mean_pvalue(u[ix],v[np.ix_(ix,ix)]),
        quadratic_pvalue(u[kernel],v[np.ix_(kernel,kernel)]),heterogeneous_pvalue(mom,0)]
    if any(p is None for p in pp):raise ArithmeticError('Unidentified omnibus component')
    return cauchy_combine(pp),dict(component_names=['linear','smooth','kernel','donor_heterogeneity'],component_pvalues=pp,
        weights=[.25]*4,bonferroni_diagnostic=min(1.,4*min(pp)),combination='analytic ACAT; dependence approximation requires calibration')

def fit(d,model,artifact,**kwargs):
    if model not in ('J','O'):raise ValueError('Fast revision only applies to J/O')
    began=time.perf_counter();null_seconds=0.;score_seconds=0.
    diagnostics=dict(revision=REVISION,route='analytic_candidate',resamples=0,pilot_resamples=0,resample_seconds=0.,
        p_floor=0.,approximation='nuisance-projected donor marginal score; empirical gates mandatory',artifact_hash=fingerprint(artifact))
    try:
        if str(d.chromosome) in artifact['training_chromosomes']:raise ValueError('Target chromosome leaked into training')
        prior=eb_prior(artifact['pilots'],float(np.mean(d.n)))
        start=time.perf_counter();null=MarginalNull(d,prior).fit();null_seconds=time.perf_counter()-start
        diagnostics['null']=null.diagnostics
        if not null.diagnostics['success']:return dict(gene_id=d.gene_id,pvalue=None,effect=None,status='invalid_null',seconds=time.perf_counter()-began,diagnostics={**diagnostics,'null_seconds':null_seconds})
        start=time.perf_counter()
        if model=='J':
            z,paths,weights,nodes=haar_dictionary(d.state);mom=conditional_quasi_moments(null,z);p,extra=j_test(mom,paths,weights,nodes)
            extra["information_approximation"]="posterior-averaged conditional BB quasi-score; donor mean removed by weighted centering"
        else:
            mom=efficient_moments(null,omnibus_dictionary(d.state));p,extra=o_test(mom)
        score_seconds=time.perf_counter()-start
        if not np.isfinite(p) or not 0<=p<=1:raise ArithmeticError('Invalid analytic tail')
        diagnostics.update(extra,null_seconds=null_seconds,analytic_seconds=score_seconds,reference='chi-square / Davies mixture; conditional BB quasi-score' if model=='J' else 'chi-square / Davies mixture with nuisance projection')
        return dict(gene_id=d.gene_id,pvalue=p,effect=None,status='requires_calibration',seconds=time.perf_counter()-began,diagnostics=diagnostics)
    except Exception as e:
        diagnostics.update(error=repr(e),null_seconds=null_seconds,analytic_seconds=score_seconds)
        return dict(gene_id=d.gene_id,pvalue=None,effect=None,status='invalid_analytic',seconds=time.perf_counter()-began,diagnostics=diagnostics)
