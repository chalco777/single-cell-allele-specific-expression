"""Analytic CPU implementation of the same fixed-orientation adaptive likelihood.

No model/statistic change: verified against Torch autodiff and independent
integration. Restricted to zero technical anchors and no graph penalty.
"""
import numpy as np
from scipy.special import expit,gammaln,digamma,polygamma,logsumexp
from .fast import WarmAdaptiveModel


class NumpyAdaptiveModel(WarmAdaptiveModel):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        d=self.data
        if self.penalty or np.any(d.bias!=0) or np.any(d.ambient!=0) or not np.all(d.phase_prob==1):
            raise ValueError('Analytic engine requires zero anchors, certain observed orientation and no penalty')
        self.nids=self.ids.numpy();self.nd=len(self.levels)
        self.choose=gammaln(d.n+1)-gammaln(d.y+1)-gammaln(d.n-d.y+1)
        self.xnodes=self.points.numpy();self.lweights=self.logweights.numpy()
        self._cache=None

    def _terms(self,theta,b,curvature=False):
        d=self.data;pdim=self.p
        k=np.exp(theta[pdim]);sd=np.exp(theta[pdim+1])
        eta=(d.X@theta[:pdim])[:,None]+b[self.nids]
        raw=expit(eta);p=np.clip(raw,1e-10,1-1e-10)
        active=(raw>1e-10)&(raw<1-1e-10)
        aa=k*p;bb=k*(1-p);y=d.y[:,None];n=d.n[:,None]
        logbb=self.choose[:,None]+gammaln(y+aa)+gammaln(n-y+bb)-gammaln(n+k)+gammaln(k)-gammaln(aa)-gammaln(bb)
        if self.fit_dropout:
            rawdelta=expit(theta[pdim+2]+theta[pdim+3]*d.capture)
            delta=np.minimum(rawdelta,1-1e-12)
        else:
            delta=np.full(len(d.y),self.fixed_dropout);rawdelta=delta
        ep=(y==0)|(y==n)
        le=np.where(y==0,np.log1p(-p),np.log(p))
        le=np.where(ep,le,-np.inf)
        with np.errstate(divide='ignore'):
            lc=np.log1p(-delta[:,None])+logbb
            lend=np.log(delta[:,None])+le
        ell=np.logaddexp(lc,lend)
        wc=np.exp(lc-ell);we=np.exp(lend-ell)
        ell=np.where(n==0,0.,ell)
        da=digamma(y+aa)-digamma(aa);db=digamma(n-y+bb)-digamma(bb)
        dp=k*(da-db);pq=p*(1-p)
        gb=dp*pq*active
        ge=np.where(y==0,-p,1-p)*active
        ge=np.where(ep,ge,0.)
        score=wc*gb+we*ge
        score=np.where(n==0,0.,score)
        if curvature:
            dpp=k*k*(polygamma(1,y+aa)-polygamma(1,aa)+polygamma(1,n-y+bb)-polygamma(1,bb))
            hb=(dpp*pq*pq+dp*pq*(1-2*p))*active
            he=-pq*active
            h=wc*hb+we*he+wc*we*(gb-ge)**2
            h=np.where(n==0,0.,h)
            return ell,score,h
        sk=wc*k*(p*da+(1-p)*db-digamma(n+k)+digamma(k))
        sk=np.where(n==0,0.,sk)
        sd0=(we-delta[:,None])*(rawdelta[:,None]<1-1e-12)
        sd0=np.where(n==0,0.,sd0)
        return ell,score,sk,sd0

    def _sum_donors(self,x):
        return np.stack([np.bincount(self.nids,weights=x[:,j],minlength=self.nd) for j in range(x.shape[1])],axis=1)

    def _joint(self,theta,b,curvature=False):
        sd=np.exp(theta[self.p+1])
        result=self._terms(theta,b,curvature=curvature)
        joint=self._sum_donors(result[0])-.5*(b/sd)**2-np.log(sd)-.5*np.log(2*np.pi)
        if not curvature:return joint
        g=self._sum_donors(result[1])-b/(sd*sd)
        h=self._sum_donors(result[2])-1/(sd*sd)
        return joint,g,h

    def _adapt_np(self,theta):
        sd=np.exp(theta[self.p+1])
        if self._cache is not None and np.max(np.abs(theta-self._cache[0]))<=.4:
            b=self._cache[1][:,None].copy()
        else:
            b=np.tile(np.array([0.,-.75,.75])*sd,(self.nd,1))
        for _ in range(25):
            old,g,h=self._joint(theta,b,True)
            step=np.clip(g/np.maximum(-h,.01/(sd*sd)),-2*sd,2*sd)
            candidate=b+step
            for _ in range(12):
                val=self._joint(theta,candidate)
                bad=val<old-1e-10
                if not np.any(bad):break
                step=np.where(bad,step*.5,step);candidate=b+step
            b=candidate
            if np.max(np.abs(step))<1e-7:break
        joint,g,h=self._joint(theta,b,True)
        best=np.argmax(joint,axis=1);center=b[np.arange(self.nd),best]
        hh=h[np.arange(self.nd),best]
        scale=1/np.sqrt(np.maximum(-hh,.01/(sd*sd)))
        self._cache=(theta.copy(),center.copy())
        return center,scale

    def likelihood_gradient(self,theta):
        theta=np.asarray(theta,dtype=float);sd=np.exp(theta[self.p+1])
        center,scale=self._adapt_np(theta)
        b=center[:,None]+scale[:,None]*self.xnodes[None,:]
        ell,sg,sk,sd0=self._terms(theta,b)
        joint=self._sum_donors(ell)-.5*(b/sd)**2-np.log(sd)-.5*np.log(2*np.pi)
        logterms=joint+np.log(scale)[:,None]+.5*np.log(2*np.pi)+.5*self.xnodes[None,:]**2+self.lweights[None,:]
        lli=logsumexp(logterms,axis=1)
        post=np.exp(logterms-lli[:,None]);cellweights=post[self.nids]
        g=np.zeros(len(theta))
        g[:self.p]=self.data.X.T@np.sum(cellweights*sg,axis=1)
        g[self.p]=np.sum(cellweights*sk)
        g[self.p+1]=np.sum(post*((b/sd)**2-1))
        if self.fit_dropout:
            ds=np.sum(cellweights*sd0,axis=1)
            g[self.p+2]=ds.sum();g[self.p+3]=ds@self.data.capture
        return float(lli.sum()),g

    def evaluate(self,theta):
        ll,g=self.likelihood_gradient(theta)
        return -ll,-g

    def loglik_tensor(self,theta):
        import torch
        ll,_=self.likelihood_gradient(theta.detach().numpy())
        return torch.tensor(ll,dtype=torch.float64)

    def with_data(self,data):
        return NumpyAdaptiveModel(data,nodes=self.nodes,fit_dropout=self.fit_dropout,fixed_dropout=self.fixed_dropout)


def numpy_lrt(model,tested,**kwargs):
    # Same test as fast_lrt, with the NumPy null/full optimizer and independent
    # fresh Torch higher-node validation. Keep implementation explicit for audit.
    from dataclasses import replace
    from scipy.stats import chi2
    import torch
    from .model import AdaptiveModel
    tested=np.asarray(tested,dtype=int);keep=np.setdiff1d(np.arange(model.p),tested)
    if not len(keep) or not len(tested):raise ValueError('Invalid tested columns')
    starts=kwargs.get('starts',2);maxiter=kwargs.get('maxiter',400);nodes=kwargs.get('check_nodes',35)
    null=NumpyAdaptiveModel(replace(model.data,X=model.data.X[:,keep]),nodes=model.nodes,
                            fit_dropout=model.fit_dropout,fixed_dropout=model.fixed_dropout)
    nf=null.fit(starts=starts,maxiter=maxiter)
    initial=np.zeros(model.p+len(nf.theta)-null.p);initial[keep]=nf.beta;initial[model.p:]=nf.theta[null.p:]
    af=model.fit(starts=starts,initial=initial,maxiter=maxiter)
    stat=2*(af.loglik-nf.loglik)
    out=dict(status='invalid_fit',pvalue=None,statistic=max(0.,stat),df=len(tested),null=nf.to_dict(),full=af.to_dict(),
             quadrature_max_loglik_difference=None,test='candidate adaptive LRT',engine='analytic NumPy; fresh Torch integration check')
    if not(nf.success and af.success and stat>=-1e-5):return out
    errors=[]
    for original,fit in [(model,af),(null,nf)]:
        ref=AdaptiveModel(original.data,nodes=nodes,fit_dropout=original.fit_dropout,fixed_dropout=original.fixed_dropout)
        ll=float(ref.loglik_tensor(torch.tensor(fit.theta,dtype=torch.float64)).detach())
        errors.append(abs(ll-fit.loglik))
    out['quadrature_max_loglik_difference']=max(errors)
    if max(errors)>.01:out['status']='integration_failed';return out
    out.update(status='requires_calibration',pvalue=float(chi2.sf(max(0.,stat),len(tested))))
    return out
