"""Fixed state dictionaries and chromosome-excluded learned features."""
import numpy as np
from scipy.special import logsumexp
from scipy.cluster.vq import kmeans2
from .persistence import fingerprint

def spline(t):
    t=np.asarray(t);return np.column_stack([t,t*t,t*t*t])
def center(z,weights):
    z=np.asarray(z,float)
    if z.ndim==1:z=z[:,None]
    z=z-np.average(z,axis=0,weights=weights)
    scale=np.sqrt(np.average(z*z,axis=0,weights=weights))
    return z[:,scale>1e-8]/scale[scale>1e-8]
def interp_shapes(t,profiles):
    grid=np.linspace(0,1,len(profiles[0]))
    return np.stack([np.interp(t,grid,p) for p in profiles],axis=1)
def clocks(meta,pca):
    # Independent total-expression leading PC; orient by experimental day, then robust affine alignment.
    day=meta.day.str.replace("day","").astype(float).to_numpy()
    x=np.asarray(pca[:,0],float)
    if np.corrcoef(x,day)[0,1]<0:x=-x
    levels=sorted(meta.donor.unique());means=np.array([np.median(x[meta.donor==i]) for i in levels]);spreads=np.array([np.std(x[meta.donor==i]) for i in levels])
    target=np.median(means);spread=np.median(spreads[spreads>0]);out={}
    xr=np.percentile(x,95)-np.percentile(x,5)
    for i,m,sd in zip(levels,means,spreads):
        # Shrink clocks to avoid extrapolating poorly observed donors.
        speed=np.clip(spread/max(sd,spread*.25),.5,2.)
        out[i]=[float(np.clip((m-target)/max(xr,1e-6),-.3,.3)),float(np.log(speed))]
    return out

def eb_prior(pilots,coverage):
    if len(pilots)<12:raise ValueError("Insufficient chromosome-excluded EB training genes")
    xx=np.column_stack([np.ones(len(pilots)),np.log1p([p["coverage"] for p in pilots])])
    yy=np.asarray([p["theta"][:2] for p in pilots])
    coef=np.linalg.lstsq(xx,yy,rcond=None)[0];err=yy-xx@coef
    return dict(mean=(np.array([1,np.log1p(coverage)])@coef).tolist(),variance=np.maximum(np.var(err,axis=0),[.5,.5]).tolist())

def make_fold(training,donor_levels,clock_map):
    """training contains training-donor outcomes from other chromosomes only."""
    if len(training)<12:raise ValueError("Insufficient fold genes")
    profiles=np.stack([r["profile"] for r in training]);profiles-=profiles.mean(axis=1,keepdims=True)
    norms=np.linalg.norm(profiles,axis=1);standard=profiles/np.maximum(norms[:,None],1e-8)
    # Deterministic kmeans, independent target chromosome; retain all module artifacts.
    shapes,_=kmeans2(standard,4,minit="++",seed=20261101)
    shapes/=np.maximum(np.linalg.norm(shapes,axis=1,keepdims=True),1e-8)
    slopes=np.stack([r["slopes"] for r in training],axis=1);slopes=np.nan_to_num(slopes)
    slopes-=slopes.mean(axis=0,keepdims=True);u,ss,v=np.linalg.svd(slopes,full_matrices=False)
    rank=min(3,u.shape[1]);f=u[:,:rank]*np.sqrt(len(u))
    # Covariance of response profiles approximates the state metric.
    cov=standard.T@standard/max(len(standard),1);grid=np.linspace(0,1,cov.shape[0]);dist=(grid[:,None]-grid[None,:])**2
    lengths=np.array([.04,.1,.25,.5]);loss=[]
    target=cov/np.sqrt(np.maximum(np.diag(cov)[:,None]*np.diag(cov)[None,:],1e-8))
    for length in lengths:
        kernel=np.exp(-dist/(2*length**2))+np.eye(len(grid))*.2
        sign,logdet=np.linalg.slogdet(kernel)
        loss.append(float(.5*(logdet+np.trace(np.linalg.solve(kernel,standard.T@standard/max(len(standard),1))))))

    weights=np.exp(-np.asarray(loss)*10);weights/=weights.sum()
    dispersion=np.median(np.stack([r["dispersion"] for r in training]),axis=0)
    dispersion-=dispersion.mean();dispersion/=max(np.std(dispersion),1e-6)
    endpoint=np.stack([r["endpoint"] for r in training])
    return dict(training_genes=[r["gene_id"] for r in training],training_chromosomes=sorted(set(r["chromosome"] for r in training)),
        pilots=[r["pilot"] for r in training if r.get("pilot")],shapes=shapes.tolist(),
        factors={str(i):f[k].tolist() for k,i in enumerate(donor_levels)},factor_rank=rank,
        kernel_lengths=lengths.tolist(),kernel_weights=weights.tolist(),dispersion=dispersion.tolist(),
        endpoint_mean=np.median(endpoint,axis=0).tolist(),endpoint_variance=np.maximum(np.var(endpoint,axis=0),[1.,.5]).tolist(),clocks=clock_map)

def hmm_weights(emissions,positions,target,normal_mean,ab_mean,sd=.12):
    """Neutral target-block emission: its outcomes never enter its weights."""
    emissions=np.asarray(emissions);positions=np.asarray(positions);d=len(emissions)
    if d<2:raise ValueError("Insufficient flanking segments for HMM")
    e=-.5*((emissions[:,None]-np.array([normal_mean,ab_mean]))/sd)**2-np.log(sd)
    e[positions==target]=0.
    trans=np.log(np.array([[.97,.03],[.15,.85]]));a=np.empty((d,2));a[0]=np.log([.9,.1])+e[0]
    for k in range(1,d):a[k]=e[k]+logsumexp(a[k-1][:,None]+trans,axis=0)
    b=np.zeros((d,2))
    for k in range(d-2,-1,-1):b[k]=logsumexp(trans+e[k+1][None,:]+b[k+1][None,:],axis=1)
    post=a+b;post-=logsumexp(post,axis=1)[:,None]
    index=np.flatnonzero(positions==target)
    if not len(index):raise ValueError("Missing target segment")
    return float(np.exp(post[index[0],1]))

def build_designs(d,model,artifact):
    if str(d.chromosome) in artifact["training_chromosomes"]:raise ValueError("Target chromosome leaked into learning")
    t=d.state.copy();ids=np.unique(d.donor)
    if model=="C":
        for donor in ids:
            if str(donor) not in artifact["clocks"]:raise ValueError("Clock unavailable")
            a,s=artifact["clocks"][str(donor)];sel=d.donor==donor;t[sel]=a+np.exp(s)*t[sel]
    z=spline(t)
    if model=="D":z=interp_shapes(t,artifact["shapes"])
    if model=="E":
        fac=[]
        for donor in d.donor:
            if str(donor) not in artifact["factors"]:raise ValueError("Factor unavailable for donor")
            fac.append(artifact["factors"][str(donor)])
        z=np.column_stack([z,t[:,None]*np.asarray(fac)])
    if model=="M":
        cols=[]
        for length,w in zip(artifact["kernel_lengths"],artifact["kernel_weights"]):
            # Fixed quadrature features of RBF kernel, no dense cell x cell matrix.
            for freq in np.arange(1,9):
                scale=np.sqrt(w*np.exp(-.5*(np.pi*freq*length)**2))
                cols.extend([scale*np.sin(np.pi*freq*t),scale*np.cos(np.pi*freq*t)])
        z=np.column_stack(cols)
    if model in ("J","N"):
        bins=np.minimum(15,np.maximum(0,(np.clip(t,0,1)*16).astype(int)))
        z=np.eye(16)[bins]
    return t,z
