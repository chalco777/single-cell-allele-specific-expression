"""Stress-test fixed Gauss-Hermite integration against independent adaptive integration."""
import json
import os
from pathlib import Path
os.environ.setdefault("OMP_NUM_THREADS","1")
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import expit, logit, logsumexp
from scipy.stats import betabinom, norm
import torch
from methods.novel.v1 import Model, simulate

ROOT=Path(__file__).resolve().parents[1]


def adaptive_loglik(data, fit):
    """Independent scipy implementation, rescaled around donor/orientation modes."""
    total=0.; errors=[]
    for i,donor in enumerate(np.unique(data.donor)):
        keep=data.donor==donor
        y,n=data.y[keep],data.n[keep]
        delta=expit(fit.dropout_coef[0]+fit.dropout_coef[1]*data.capture[keep])
        joint=[]
        for sign in (1,-1):
            def logdensity(b):
                bio=expit(sign*(data.X[keep]@fit.beta+b))
                mixed=(1-data.ambient[keep])*bio+data.ambient[keep]*data.ambient_alt[keep]
                p=expit(logit(np.clip(mixed,1e-10,1-1e-10))+data.bias[keep])
                mass=(1-delta)*betabinom.pmf(y,n,fit.concentration*p,fit.concentration*(1-p))
                mass+=delta*np.where(y==0,1-p,np.where(y==n,p,0.))
                mass[n==0]=1.
                return float(np.log(np.maximum(mass,1e-300)).sum()+norm.logpdf(b,scale=fit.donor_sd))
            grid=np.linspace(-10*fit.donor_sd,10*fit.donor_sd,121)
            j=int(np.argmax([logdensity(b) for b in grid]))
            lo,hi=grid[max(j-1,0)],grid[min(j+1,len(grid)-1)]
            mode=minimize_scalar(lambda b:-logdensity(b),bounds=(lo,hi),method="bounded")
            center=logdensity(mode.x)
            integral,error=quad(lambda b:np.exp(logdensity(b)-center),grid[0],grid[-1],
                                epsabs=1e-10,epsrel=1e-9,points=[mode.x],limit=200)
            joint.append(center+np.log(integral)); errors.append(error)
        q=data.phase_prob[i]
        total+=logsumexp([np.log(q)+joint[0] if q else -np.inf,np.log1p(-q)+joint[1] if q<1 else -np.inf])
    return float(total),float(max(errors))


def main():
    torch.set_num_threads(1)
    output=ROOT/"simulations/results/v1_quadrature.json"
    if output.exists():
        raise FileExistsError("Preserve existing diagnostics")
    rows=[]
    for sd,cells in [(.4,25),(.9,100)]:
        data,_=simulate(seed=904,donors=20,cells=cells,coverage=30,effect=.8,donor_sd=sd)
        for nodes in (15,25,45,75):
            fit=Model(data,nodes=nodes).fit(starts=3)
            reference,err=adaptive_loglik(data,fit)
            rows.append({"generating_donor_sd":sd,"cells_per_donor":cells,"nodes":nodes,
                         "fit":fit.to_dict(),"adaptive_loglik_at_fit":reference,"integration_error_estimate":err,
                         "fixed_minus_adaptive_loglik":fit.loglik-reference})
            print(sd,cells,nodes,fit.beta[1],fit.loglik-reference,flush=True)
    output.write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
