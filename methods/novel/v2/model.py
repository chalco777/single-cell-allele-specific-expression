"""Adaptive donor quadrature for the v1 generative model; provisional v2 inference."""
from dataclasses import replace
import numpy as np
from scipy.stats import chi2
import torch
from methods.novel.v1.model import Counts, Fit, Model, endpoint_logpmf


class AdaptiveModel(Model):
    """Mode/curvature-adapted Hermite integration with detached quadrature tuning.

    Detachment does not change the exact integral derivative. Finite-node derivative
    accuracy and integration accuracy must both be checked, including multimodal cases.
    """
    def _cell_ll(self, beta, k, delta, b, sign):
        eta=(self.t["X"]@beta)[:,None]+b[self.ids]
        bio=torch.sigmoid(sign*eta)
        mixed=(1-self.t["ambient"][:,None])*bio+self.t["ambient"][:,None]*self.t["ambient_alt"][:,None]
        p=torch.sigmoid(torch.logit(torch.clamp(mixed,1e-10,1-1e-10))+self.t["bias"][:,None])
        return endpoint_logpmf(self.t["y"][:,None],self.t["n"][:,None],p,k,delta[:,None])

    def _posterior(self,b,theta,sign):
        beta,k,sd,delta=self.components(theta)
        ell=self._cell_ll(beta,k,delta,b[:,None],sign).squeeze(1)
        joint=torch.zeros(len(self.levels),dtype=torch.float64).index_add(0,self.ids,ell)
        return joint-.5*(b/sd).square()-torch.log(sd)-.5*np.log(2*np.pi)

    def _adapt(self,theta,sign):
        detached=theta.detach()
        sd=float(torch.exp(detached[self.p+1]))
        best=None
        # Three deterministic modes guard against a poor initial curvature.
        for start in (0.,-.75,.75):
            b=torch.full((len(self.levels),),start*sd,dtype=torch.float64)
            for _ in range(20):
                b=b.detach().requires_grad_(True)
                joint=self._posterior(b,detached,sign)
                gradient,=torch.autograd.grad(joint.sum(),b,create_graph=True)
                hessian,=torch.autograd.grad(gradient.sum(),b)
                step=gradient/torch.clamp(-hessian,min=1/(sd*sd)*.01)
                step=torch.clamp(step,min=-2*sd,max=2*sd).detach()
                old=joint.detach(); current=b.detach()
                candidate=current+step
                for _ in range(12):
                    val=self._posterior(candidate,detached,sign).detach()
                    bad=val<old-1e-10
                    if not bool(bad.any()): break
                    step=torch.where(bad,step*.5,step); candidate=current+step
                b=candidate
                if float(torch.max(torch.abs(step)))<1e-7: break
            b=b.detach().requires_grad_(True)
            joint=self._posterior(b,detached,sign)
            gradient,=torch.autograd.grad(joint.sum(),b,create_graph=True)
            hessian,=torch.autograd.grad(gradient.sum(),b)
            scale=torch.rsqrt(torch.clamp(-hessian,min=1/(sd*sd)*.01)).detach()
            val=joint.detach()
            if best is None:
                best=(val,b.detach(),scale)
            else:
                better=val>best[0]
                best=tuple(torch.where(better,new,old) for new,old in zip((val,b.detach(),scale),best))
        return best[1],best[2]

    def loglik_tensor(self,theta):
        beta,k,sd,delta=self.components(theta)
        q=self.t["phase_prob"]
        ll=[]
        signs=(1.,) if bool((q==1).all()) else (-1.,) if bool((q==0).all()) else (1.,-1.)
        for sign in signs:
            center,scale=self._adapt(theta,sign)
            b=center[:,None]+scale[:,None]*self.points[None,:]
            cell=self._cell_ll(beta,k,delta,b,sign)
            joint=torch.zeros((len(self.levels),self.nodes),dtype=torch.float64).index_add(0,self.ids,cell)
            normal=-.5*(b/sd).square()-torch.log(sd)-.5*np.log(2*np.pi)
            logchange=torch.log(scale)[:,None]+.5*np.log(2*np.pi)+.5*self.points[None,:].square()
            ll.append(torch.logsumexp(joint+normal+logchange+self.logweights[None,:],dim=1))
        if len(signs)==1:
            return ll[0].sum()
        lp=torch.where(q>0,torch.log(torch.clamp(q,min=1e-300)),-torch.inf)
        lm=torch.where(q<1,torch.log(torch.clamp(1-q,min=1e-300)),-torch.inf)
        return torch.logaddexp(lp+ll[0],lm+ll[1]).sum()

    def with_data(self,data):
        return AdaptiveModel(data,nodes=self.nodes,fit_dropout=self.fit_dropout,fixed_dropout=self.fixed_dropout,
                             graph=self.graph,penalty=self.penalty)


def likelihood_ratio_test(model,tested,*,starts=2,maxiter=300,check_nodes=35,tolerance=.01):
    """Regular-context LRT candidate; calibration must pass before scientific use.

    Unpenalized fits only. This is not the v1 nuisance-refitted bootstrap. No p-value
    is emitted for failed optimization, nesting, or quadrature diagnostics.
    """
    if model.penalty:
        raise ValueError("Asymptotic LRT is not justified for penalized fits")
    if not np.all(np.isin(model.data.phase_prob,[0.,1.])):
        raise ValueError("Symmetric/uncertain latent phase requires separate nonregular calibration or bootstrap")
    tested=np.asarray(tested,dtype=int)
    keep=np.setdiff1d(np.arange(model.p),tested)
    if not len(keep) or not len(tested) or len(np.unique(tested))!=len(tested) or (tested<0).any() or (tested>=model.p).any():
        raise ValueError("Invalid tested columns")
    null=AdaptiveModel(replace(model.data,X=model.data.X[:,keep]),nodes=model.nodes,
                       fit_dropout=model.fit_dropout,fixed_dropout=model.fixed_dropout)
    nf=null.fit(starts=starts,maxiter=maxiter)
    initial=np.zeros(model.p+len(nf.theta)-null.p)
    initial[keep]=nf.beta; initial[model.p:]=nf.theta[null.p:]
    af=model.fit(starts=starts,initial=initial,maxiter=maxiter)
    statistic=2*(af.loglik-nf.loglik)
    out={"status":"invalid_fit","pvalue":None,"statistic":max(0.,statistic),"df":len(tested),
         "null":nf.to_dict(),"full":af.to_dict(),"quadrature_max_loglik_difference":None,
         "test":"candidate asymptotic context LRT; empirical calibration required"}
    if not(nf.success and af.success and statistic>=-1e-5): return out
    differences=[]
    for original,fit in [(model,af),(null,nf)]:
        checked=AdaptiveModel(original.data,nodes=check_nodes,fit_dropout=original.fit_dropout,fixed_dropout=original.fixed_dropout)
        ll=float(checked.loglik_tensor(torch.tensor(fit.theta,dtype=torch.float64)).detach())
        differences.append(abs(ll-fit.loglik))
    out["quadrature_max_loglik_difference"]=max(differences)
    if max(differences)>tolerance:
        out["status"]="integration_failed"; return out
    out.update(status="requires_calibration",pvalue=float(chi2.sf(max(statistic,0.),len(tested))))
    return out
