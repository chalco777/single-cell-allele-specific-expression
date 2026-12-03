"""Davies mixture tails and Besag-Clifford terminal p-values."""
import ctypes,sys
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from scipy.optimize._numdiff import approx_derivative
from .null import MarginalNull

class Chi2s(ctypes.Structure):
    _fields_=[("coefs",ctypes.POINTER(ctypes.c_double)),("ncents",ctypes.POINTER(ctypes.c_double)),("dofs",ctypes.POINTER(ctypes.c_int)),("n",ctypes.c_int)]
class Info(ctypes.Structure):
    _fields_=[("emag",ctypes.c_double),("niterms",ctypes.c_int),("nints",ctypes.c_int),("intv",ctypes.c_double),("truc",ctypes.c_double),("sd",ctypes.c_double),("ncycles",ctypes.c_int)]
def mixture_sf(q,weights):
    w=np.asarray(weights,float);w=w[w>max(w.max(initial=0)*1e-10,1e-12)]
    if not len(w):return 1. if q<=1e-12 else None
    if np.max(w)-np.min(w)<1e-10*max(w):return float(chi2.sf(q/w.mean(),len(w)))
    root=Path(__file__).resolve().parents[3]
    names=["libchi2comb.dylib"] if sys.platform=="darwin" else ["libchi2comb.so","libchi2comb.so.0"]
    candidates=[root/".envs"/prefix/"lib"/name for prefix in ("cluster-scdali","scdali") for name in names]
    path=next((p for p in candidates if p.exists()),None)
    if path is None:raise RuntimeError("Davies chi2comb shared library unavailable")
    lib=ctypes.CDLL(str(path));fn=lib.chi2comb_cdf
    fn.argtypes=[ctypes.c_double,ctypes.POINTER(Chi2s),ctypes.c_double,ctypes.c_int,ctypes.c_double,ctypes.POINTER(Info),ctypes.POINTER(ctypes.c_double)];fn.restype=ctypes.c_int
    # Reflect Q to evaluate survival directly, avoiding 1-CDF cancellation.
    ww=np.ascontiguousarray(-w,dtype=np.float64);nc=np.zeros(len(w),dtype=np.float64);df=np.ones(len(w),dtype=np.int32)
    arg=Chi2s(ww.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),nc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),df.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),len(w))
    info=Info();result=ctypes.c_double()
    err=fn(-float(q),ctypes.byref(arg),0.,1000000,1e-8,ctypes.byref(info),ctypes.byref(result))
    if err!=0 or not 0<=result.value<=1:raise ArithmeticError("Davies failed: "+str(err))
    return float(min(1.,result.value+1e-8))

def bc_terminal(exceedances,draws,maximum,h=20):
    if draws<maximum and exceedances<h:raise ValueError("Not a legal terminal stopping point")
    return float(h/draws if draws<maximum else (exceedances+1)/(maximum+1))

def analytic_score(null,z,model):
    """Candidate efficient marginal score; calibration required, not automatic validity."""
    from .models import donor_center
    if model=="M":
        z=np.asarray(z,float).copy()
        for i in range(null.nd):
            keep=null.ids==i;z[keep]-=np.average(z[keep],axis=0,weights=null.info[keep])
    else:z=donor_center(z,null.ids,null.info)
    p=z.shape[1]
    if not p:raise ValueError("No state contrast")
    def moments(theta):
        _,post,b,sg,hg,_,_=null.posterior(theta);us=[];js=[]
        for i in range(null.nd):
            keep=null.ids==i;zz=z[keep];s=zz.T@(sg[keep]*null.weights[i]);u=s@post[i]
            cov=(s*post[i])@s.T-np.outer(u,u)
            h=zz.T@(zz*np.sum(hg[keep]*post[i],axis=1)[:,None]*null.weights[i])
            us.append(u);js.append(-h-cov)
        return np.asarray(us),np.asarray(js)
    us,js=moments(null.theta)
    # Numerical derivative of the integrated score retains donor-intercept uncertainty.
    cross=-approx_derivative(lambda th:moments(th)[0].ravel(),null.theta,method="3-point").reshape(null.nd,p,-1)
    hess=approx_derivative(lambda th:null.evaluate(th)[1],null.theta,method="3-point")
    hess=(hess+hess.T)/2
    if np.linalg.eigvalsh(hess).min()<=1e-7:raise ArithmeticError("Nonpositive nuisance information")
    inv=np.linalg.inv(hess);c=cross.sum(axis=0)
    cov=js.sum(axis=0)-c@inv@c.T;cov=(cov+cov.T)/2
    eig,vec=np.linalg.eigh(cov);tol=max(abs(eig).max(initial=0)*1e-6,1e-8)
    if eig.min(initial=0)<-tol:raise ArithmeticError("Nonpositive efficient state information")
    keep=eig>tol
    if not keep.any():raise ArithmeticError("No identifiable score contrast")
    u=us.sum(axis=0)
    if model=="M":pmean=mixture_sf(float(u@u),eig[keep])
    else:pmean=float(chi2.sf(np.sum((vec[:,keep].T@u)**2/eig[keep]),sum(keep)))
    crosslinear=cross[:,0,:];covlin=np.diag(js[:,0,0])-crosslinear@inv@crosslinear.T;covlin=(covlin+covlin.T)/2
    el=np.linalg.eigvalsh(covlin)
    if el.min(initial=0)<-max(np.abs(el).max(initial=0)*1e-6,1e-8):raise ArithmeticError("Nonpositive donor-slope information")
    phet=mixture_sf(float(np.sum(us[:,0]**2)),el)
    if pmean is None or phet is None:raise ArithmeticError("Unidentified mixture tail")
    return dict(pvalue=min(1.,2*min(pmean,phet)),fixed_pvalue=pmean,donor_slope_pvalue=phet,
        reference="nuisance-projected marginal Gaussian score; Davies chi-square mixture; Bonferroni two components",
        state_rank=int(sum(keep)),status="requires_calibration",eb_penalty="retained in nuisance information; sparse-regime calibration mandatory")
