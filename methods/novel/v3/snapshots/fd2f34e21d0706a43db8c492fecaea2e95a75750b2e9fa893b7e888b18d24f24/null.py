"""Float64 marginal BB/endpoint likelihood, adaptive donor integration and EB MAP."""
from dataclasses import dataclass
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import expit,logit,gammaln,digamma,polygamma,logsumexp
from scipy.optimize import minimize

@dataclass
class GeneInput:
    gene_id:str
    y:np.ndarray
    n:np.ndarray
    donor:np.ndarray
    state:np.ndarray
    capture:np.ndarray
    day:np.ndarray
    cell_index:np.ndarray
    chromosome:str="unknown"
    position:int=0
    line:np.ndarray|None=None
    def __post_init__(self):
        for k in ("y","n","donor","state","capture","day","cell_index"):
            setattr(self,k,np.asarray(getattr(self,k)))
        n=len(self.y)
        if not n or any(len(getattr(self,k))!=n for k in ("n","donor","state","capture","day","cell_index")):raise ValueError("Mismatched input")
        if not all(np.isfinite(getattr(self,k)).all() for k in ("y","n","state","capture")):raise ValueError("Nonfinite input")
        if np.any(self.y<0) or np.any(self.n<self.y) or np.any(self.y!=np.floor(self.y)) or np.any(self.n!=np.floor(self.n)):raise ValueError("Invalid integer counts")
        if not np.any(self.n>0):raise ValueError("No informative cells")

class MarginalNull:
    def __init__(self,d,prior=None,endpoint=False,dynamic=None,nodes=15,donor_weights=None):
        self.d=d;self.levels,self.ids=np.unique(d.donor,return_inverse=True);self.nd=len(self.levels)
        self.nodes=nodes;z,w=hermgauss(nodes);self.z=z*np.sqrt(2);self.lw=np.log(w/np.sqrt(np.pi))
        self.prior=prior;self.endpoint=endpoint
        self.dynamic=np.zeros(len(d.y)) if dynamic is None else np.asarray(dynamic)
        self.dynamic_fit=dynamic is not None
        self.weights=np.ones(self.nd) if donor_weights is None else np.asarray(donor_weights)
        if endpoint and (sum(d.n>=3)<20 or np.ptp(d.capture)<1e-8):raise ValueError("Endpoint not identifiable")
        self.choose=gammaln(d.n+1)-gammaln(d.y+1)-gammaln(d.n-d.y+1)
        self.bounds=[(-8,8),(-2.3,9.2),(-5,1.1)]+([(-12,3),(-4,4)] if endpoint else [])+([(-3,3)] if self.dynamic_fit else [])
    def sumids(self,x):return np.stack([np.bincount(self.ids,weights=x[:,q],minlength=self.nd) for q in range(x.shape[1])],axis=1)
    def terms(self,theta,b):
        d=self.d;p=expit(np.clip(theta[0]+b[self.ids],-22,22));k=np.exp(theta[1]+(theta[-1]*self.dynamic[:,None] if self.dynamic_fit else np.zeros((len(d.y),1))))
        y=d.y[:,None];n=d.n[:,None];a=k*p;bb=k*(1-p)
        ll=self.choose[:,None]+gammaln(y+a)+gammaln(n-y+bb)-gammaln(n+k)+gammaln(k)-gammaln(a)-gammaln(bb)
        da=digamma(y+a)-digamma(a);db=digamma(n-y+bb)-digamma(bb);pq=p*(1-p)
        sg=k*(da-db)*pq
        hg=k*k*(polygamma(1,y+a)-polygamma(1,a)+polygamma(1,n-y+bb)-polygamma(1,bb))*pq*pq+sg*(1-2*p)
        sk=k*(p*da+(1-p)*db-digamma(n+k)+digamma(k))
        ds=np.zeros_like(ll)
        if self.endpoint:
            delta=expit(theta[3]+theta[4]*d.capture)[:,None]
            end=(y==0)|(y==n);le=np.where(y==0,np.log1p(-p),np.log(p));le=np.where(end,le,-np.inf)
            l0=np.log1p(-delta)+ll;l1=np.log(delta)+le
            mix=np.logaddexp(l0,l1);wc=np.exp(l0-mix);we=np.exp(l1-mix)
            se=np.where(y==0,-p,1-p);se=np.where(end,se,0)
            hg=wc*hg-we*pq+wc*we*(sg-se)**2
            sg=wc*sg+we*se;sk=wc*sk;ds=we-delta;ll=mix
        zero=n==0
        return tuple(np.where(zero,0.,v) for v in (ll,sg,hg,sk,ds))
    def joint(self,theta,b):
        ll,sg,hg,_,_=self.terms(theta,b);sd=np.exp(theta[2])
        w=self.weights[:,None]
        return w*self.sumids(ll)-.5*(b/sd)**2-np.log(sd)-.5*np.log(2*np.pi),w*self.sumids(sg)-b/sd**2,w*self.sumids(hg)-1/sd**2
    def posterior(self,theta):
        sd=np.exp(theta[2]);b=np.tile(np.array([-.75,0,.75])*sd,(self.nd,1))
        for _ in range(35):
            old,g,h=self.joint(theta,b);step=np.clip(g/np.maximum(-h,.01/sd**2),-2*sd,2*sd)
            for __ in range(16):
                new=b+step;bad=self.joint(theta,new)[0]<old-1e-10
                if not np.any(bad):break
                step=np.where(bad,step*.5,step)
            b=b+step
            if np.max(np.abs(step))<1e-8:break
        val,g,h=self.joint(theta,b);ii=np.argmax(val,axis=1);cent=b[np.arange(self.nd),ii];hh=h[np.arange(self.nd),ii]
        scale=1/np.sqrt(np.maximum(-hh,.01/sd**2))
        b=cent[:,None]+scale[:,None]*self.z
        ll,sg,hg,sk,ds=self.terms(theta,b)
        joint=self.joint(theta,b)[0]
        lt=joint+np.log(scale[:,None])+.5*np.log(2*np.pi)+.5*self.z**2+self.lw
        lli=logsumexp(lt,axis=1);post=np.exp(lt-lli[:,None])
        return float(lli.sum()),post,b,sg,hg,sk,ds
    def evaluate(self,theta):
        ll,post,b,sg,hg,sk,ds=self.posterior(theta);cw=post[self.ids]*self.weights[self.ids,None]
        grad=[np.sum(cw*sg),np.sum(cw*sk),np.sum(post*((b/np.exp(theta[2]))**2-1))]
        if self.endpoint:grad.extend([np.sum(cw*ds),np.sum(cw*ds*self.d.capture[:,None])])
        if self.dynamic_fit:grad.append(np.sum(cw*sk*self.dynamic[:,None]))
        grad=np.asarray(grad);pen=0.
        if self.prior is not None:
            indices=[1,2];values=np.array([theta[1],2*theta[2]])
            mean=np.asarray(self.prior["mean"]);var=np.asarray(self.prior["variance"]);err=values-mean
            pen=.5*np.sum(err**2/var);grad[1]-=err[0]/var[0];grad[2]-=2*err[1]/var[1]
            if self.endpoint and "endpoint_mean" in self.prior:
                ee=theta[3:5]-np.asarray(self.prior["endpoint_mean"]);vv=np.asarray(self.prior["endpoint_variance"])
                pen+=.5*np.sum(ee**2/vv);grad[3:5]-=ee/vv
        if self.dynamic_fit:pen+=.5*(theta[-1]/2)**2;grad[-1]-=theta[-1]/4
        return -ll+pen,-grad
    def fit(self):
        d=self.d;base=np.array([logit(np.clip(d.y.sum()/d.n.sum(),.001,.999)),np.log(20),np.log(.4)]+([-2.,.2] if self.endpoint else [])+([0.] if self.dynamic_fit else []))
        if self.prior is not None:base[1]=self.prior["mean"][0];base[2]=self.prior["mean"][1]/2
        attempts=[]
        for sd in (.15,.6):
            x=base.copy();x[2]=np.log(sd)
            res=minimize(self.evaluate,x,jac=True,method="L-BFGS-B",bounds=self.bounds,options={"maxiter":300,"ftol":1e-10,"gtol":1e-6})
            _,gr=self.evaluate(res.x);pg=gr.copy()
            for k,(lo,hi) in enumerate(self.bounds):
                if res.x[k]<=lo+1e-6 and gr[k]>0 or res.x[k]>=hi-1e-6 and gr[k]<0:pg[k]=0
            attempts.append((res,float(np.max(np.abs(pg)))))
        valid=[x for x in attempts if x[0].success and x[1]<=.01]
        res,g=min(valid or attempts,key=lambda x:x[0].fun)
        ll,post,b,sg,hg,sk,ds=self.posterior(res.x)
        ref=MarginalNull(d,self.prior,self.endpoint,self.dynamic if self.dynamic_fit else None,nodes=35,donor_weights=self.weights)
        check=ref.posterior(res.x)[0];err=abs(check-ll)
        if err>.01:
            # Deterministic numerical repair, not a new hypothesis or outcome-dependent tuning.
            fine=ref;rr=minimize(fine.evaluate,res.x,jac=True,method="L-BFGS-B",bounds=self.bounds,options={"maxiter":300,"ftol":1e-11,"gtol":1e-6})
            _,gg=fine.evaluate(rr.x);gg=gg.copy()
            for k,(lo,hi) in enumerate(self.bounds):
                if rr.x[k]<=lo+1e-6 and gg[k]>0 or rr.x[k]>=hi-1e-6 and gg[k]<0:gg[k]=0
            ll,post,b,sg,hg,sk,ds=fine.posterior(rr.x)
            check=MarginalNull(d,self.prior,self.endpoint,self.dynamic if self.dynamic_fit else None,nodes=65,donor_weights=self.weights).posterior(rr.x)[0]
            err=abs(check-ll);res=rr;g=float(np.max(np.abs(gg)));self.nodes=35;self.z=fine.z;self.lw=fine.lw
        self.theta=res.x;self.post=post;self.b=b;self.sg=sg;self.hg=hg
        self.residual=np.sum(post[self.ids]*sg,axis=1)*self.weights[self.ids]
        self.info=np.maximum(1e-6,-np.sum(post[self.ids]*hg,axis=1)*self.weights[self.ids])
        self.diagnostics=dict(success=bool(res.success and g<=.01 and err<=.01),gradient_max=g,integration_error=err,theta=res.x.tolist(),loglik=ll,nodes=self.nodes,message=str(res.message),prior=self.prior)
        return self
    def simulate(self,rng):
        d=self.d;b=rng.normal(0,np.exp(self.theta[2]),self.nd);mu=expit(self.theta[0]+b[self.ids]);k=np.exp(self.theta[1]+(self.theta[-1]*self.dynamic if self.dynamic_fit else 0))
        pp=rng.beta(k*mu,k*(1-mu));y=rng.binomial(d.n,pp)
        if self.endpoint:
            delta=expit(self.theta[3]+self.theta[4]*d.capture);ep=rng.random(len(y))<delta;y=np.where(ep,rng.binomial(1,mu)*d.n,y)
        return y

    def condition(self,theta):
        """Recompute donor posterior at fixed nuisance, without optimization."""
        self.theta=np.asarray(theta).copy()
        ll,post,b,sg,hg,sk,ds=self.posterior(self.theta)
        ref=MarginalNull(self.d,self.prior,self.endpoint,self.dynamic if self.dynamic_fit else None,nodes=35,donor_weights=self.weights)
        check=ref.posterior(self.theta)[0];err=abs(ll-check)
        if err>.01:
            self.nodes=35;self.z=ref.z;self.lw=ref.lw
            ll,post,b,sg,hg,sk,ds=self.posterior(self.theta)
            check=MarginalNull(self.d,self.prior,self.endpoint,self.dynamic if self.dynamic_fit else None,nodes=65,donor_weights=self.weights).posterior(self.theta)[0];err=abs(ll-check)
        self.post=post;self.b=b;self.sg=sg;self.hg=hg
        self.residual=np.sum(post[self.ids]*sg,axis=1)*self.weights[self.ids]
        self.info=np.maximum(1e-6,-np.sum(post[self.ids]*hg,axis=1)*self.weights[self.ids])
        self.diagnostics=dict(success=bool(err<=.01),integration_error=err,theta=self.theta.tolist(),loglik=ll,fixed_nuisance=True)
        return self
