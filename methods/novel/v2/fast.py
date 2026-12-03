"""Warm-start acceleration of the same adaptive likelihood, with fresh final checks."""
from dataclasses import replace
import numpy as np
from scipy.stats import chi2
import torch
from .model import AdaptiveModel


class WarmAdaptiveModel(AdaptiveModel):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self._mode_cache={}

    def _adapt(self,theta,sign):
        t=theta.detach()
        previous=self._mode_cache.get(sign)
        # Large parameter changes use all original deterministic starts.
        if previous is None or float(torch.max(torch.abs(t-previous[0])))>.4:
            center,scale=super()._adapt(theta,sign)
            self._mode_cache[sign]=(t.clone(),center.clone())
            return center,scale
        b=previous[1].clone();sd=float(torch.exp(t[self.p+1]))
        for _ in range(15):
            b=b.detach().requires_grad_(True)
            joint=self._posterior(b,t,sign)
            g,=torch.autograd.grad(joint.sum(),b,create_graph=True)
            h,=torch.autograd.grad(g.sum(),b)
            if not bool(torch.isfinite(h).all()) or bool((h>=0).any()):
                center,scale=super()._adapt(theta,sign)
                self._mode_cache[sign]=(t.clone(),center.clone())
                return center,scale
            step=torch.clamp(g/(-h),min=-2*sd,max=2*sd).detach()
            old=joint.detach();current=b.detach();candidate=current+step
            for _ in range(12):
                val=self._posterior(candidate,t,sign).detach()
                bad=val<old-1e-10
                if not bool(bad.any()):break
                step=torch.where(bad,step*.5,step);candidate=current+step
            b=candidate
            if float(torch.max(torch.abs(step)))<1e-7:break
        b=b.detach().requires_grad_(True)
        joint=self._posterior(b,t,sign)
        g,=torch.autograd.grad(joint.sum(),b,create_graph=True)
        h,=torch.autograd.grad(g.sum(),b)
        if float(torch.max(torch.abs(g.detach())))>1e-4 or bool((h>=0).any()):
            center,scale=super()._adapt(theta,sign)
        else:
            center,scale=b.detach(),torch.rsqrt(-h).detach()
        self._mode_cache[sign]=(t.clone(),center.clone())
        return center,scale

    def with_data(self,data):
        return WarmAdaptiveModel(data,nodes=self.nodes,fit_dropout=self.fit_dropout,fixed_dropout=self.fixed_dropout,
                                 graph=self.graph,penalty=self.penalty)


def fast_lrt(model,tested,*,starts=2,maxiter=300,check_nodes=25,tolerance=.01):
    if model.penalty or not np.all(np.isin(model.data.phase_prob,[0.,1.])):
        raise ValueError("Use only unpenalized fixed-orientation regular-context LRT")
    tested=np.asarray(tested,dtype=int);keep=np.setdiff1d(np.arange(model.p),tested)
    if not len(keep) or not len(tested) or len(np.unique(tested))!=len(tested) or (tested<0).any() or (tested>=model.p).any():
        raise ValueError("Invalid tested columns")
    null=WarmAdaptiveModel(replace(model.data,X=model.data.X[:,keep]),nodes=model.nodes,
                           fit_dropout=model.fit_dropout,fixed_dropout=model.fixed_dropout)
    nf=null.fit(starts=starts,maxiter=maxiter)
    initial=np.zeros(model.p+len(nf.theta)-null.p);initial[keep]=nf.beta;initial[model.p:]=nf.theta[null.p:]
    af=model.fit(starts=starts,initial=initial,maxiter=maxiter)
    stat=2*(af.loglik-nf.loglik)
    out=dict(status="invalid_fit",pvalue=None,statistic=max(0.,stat),df=len(tested),null=nf.to_dict(),full=af.to_dict(),
             quadrature_max_loglik_difference=None,test="candidate adaptive LRT",engine="warm adaptive; fresh 3-start node check")
    if not(nf.success and af.success and stat>=-1e-5):return out
    errors=[]
    for original,fit in [(model,af),(null,nf)]:
        # Deliberately do not warm-start this check: repeat all original posterior-mode starts.
        check=AdaptiveModel(original.data,nodes=check_nodes,fit_dropout=original.fit_dropout,fixed_dropout=original.fixed_dropout)
        ll=float(check.loglik_tensor(torch.tensor(fit.theta,dtype=torch.float64)).detach())
        errors.append(abs(ll-fit.loglik))
    out['quadrature_max_loglik_difference']=max(errors)
    if max(errors)>tolerance:out['status']='integration_failed';return out
    out.update(status='requires_calibration',pvalue=float(chi2.sf(max(0.,stat),len(tested))))
    return out
