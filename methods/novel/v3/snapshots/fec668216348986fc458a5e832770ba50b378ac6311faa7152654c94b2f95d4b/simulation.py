"""Independent generative mechanisms and learned synthetic artifacts; never oracle target effects."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import expit
from . import MODELS
from .null import GeneInput
from .data import train_record
from .features import make_fold,hmm_weights,clocks
from .run import seed_for
from .persistence import atomic,fingerprint

GENERATORS=("DAESC_BB","DAESC_Mix","scDALI","airpart",*MODELS,"variance_only","capture_confounded")

def metadata(seed=20261101,donors=20,cells=25):
    rng=np.random.default_rng(seed);i=np.repeat(np.arange(donors),cells);t=np.tile(np.linspace(0,1,cells),donors)
    capture=rng.normal(size=len(i));day=np.minimum(3,(t*4).astype(int))
    result=pd.DataFrame(dict(donor=i,day=np.array(["day"+str(k) for k in day]),group=day,state=t,capture=capture,
        split="training",donor_long_id=i.astype(str),source_index=np.arange(len(i))))
    result.attrs["latent_seed"]=seed
    return result

def generate(generator,coverage,effect,seed,meta,gene="sim",chromosome="1",position=20000000):
    rng=np.random.default_rng(seed);t=meta.state.to_numpy();donor=meta.donor.to_numpy();levels,ids=np.unique(donor,return_inverse=True);nd=len(levels)
    capture=meta.capture.to_numpy();b=rng.normal(0,.4,nd)
    shape=t-.5;amplitude=np.ones(nd);disp=np.full(len(t),20.);drop=np.zeros(len(t))
    if generator in ("DAESC_Mix","B","E"):amplitude=rng.choice([-1.,1.],nd)
    if generator=="B":amplitude*=rng.binomial(1,.25,nd)*2
    if generator in ("C",):
        shared_rng=np.random.default_rng(seed_for(meta.attrs["latent_seed"],"clock_truth"))
        shift=shared_rng.normal(0,.15,nd);speed=np.exp(shared_rng.normal(0,.2,nd));shape=np.clip(shift[ids]+speed[ids]*t,0,1)-.5
    if generator=="D":shape=[np.sin(2*np.pi*t),(t-.5)**2-.1,np.tanh(10*(t-.5))][int(rng.integers(3))]
    if generator in ("scDALI","M"):
        basis=np.column_stack([np.sin(np.pi*k*t)*np.exp(-.5*(np.pi*k*.15)**2) for k in range(1,13)])
        shape=basis@rng.normal(size=basis.shape[1]);shape/=max(np.std(shape),1e-6)
    if generator=="E":
        shared_rng=np.random.default_rng(seed_for(meta.attrs["latent_seed"],"trans_factors"))
        factors=shared_rng.normal(size=(nd,3));amplitude*=1+factors@rng.normal(size=3)/np.sqrt(3)
    if generator in ("airpart","N"):shape=(t>.3).astype(float)-2*(t>.7)
    if generator=="J":shape=np.exp(-.5*((t-.55)/.07)**2)
    if generator=="O":
        choice=rng.choice(["linear","spline","kernel","donor"])
        if choice=="spline":shape=(t-.5)**2-.1
        elif choice=="kernel":shape=np.sin(4*np.pi*t)
        elif choice=="donor":amplitude=rng.normal(0,1,nd)
    if generator in ("A","C","F","H","I","J","N","O"):amplitude*=1+rng.normal(0,.25,nd)
    if generator in ("H","variance_only"):disp=np.exp(np.log(20)+1.4*(t-.5))
    if generator in ("I","capture_confounded"):drop=expit(-2+.7*capture)
    # Artifact is state-constant but changes with line and segment: cannot be labeled a dynamic true effect.
    if generator=="F":
        block=position//10000000
        shared_rng=np.random.default_rng(seed_for(meta.attrs["latent_seed"],"chromosome_aberration",chromosome))
        aberrant=shared_rng.binomial(1,.1,nd).astype(bool)
        for _ in range(block):aberrant=shared_rng.random(nd)<np.where(aberrant,.85,.03)
        b+=aberrant*rng.choice([-2.,2.],nd)
    if generator=="capture_confounded":
        capture=.7*(t-.5)+.3*capture;drop=expit(-2+2*capture)
    n=rng.poisson(coverage*np.exp(-.15*capture))
    mu=expit(.1+b[ids]+effect*amplitude[ids]*shape);pp=rng.beta(disp*mu,disp*(1-mu));y=rng.binomial(n,pp)
    ep=rng.random(len(t))<drop;y=np.where(ep,rng.binomial(1,mu)*n,y)
    # Keep integer N and identical observed metadata for every method.
    return GeneInput(gene,y,n,donor,t,capture,meta.day.to_numpy(),np.arange(len(t)),chromosome,position,meta.donor_long_id.to_numpy())

def training_artifact(coverage,seed=20261101,training_genes=60):
    meta=metadata(seed);levels=np.unique(meta.donor);ys=[];ns=[];genes=[]
    for k in range(training_genes):
        # Independent training mixture, target genes never enter this panel.
        family=GENERATORS[k%len(GENERATORS)]
        d=generate(family,coverage,0. if k%3==0 else .5,seed_for(seed,"train",k),meta,gene="training_"+str(k),chromosome="2",position=k*1000000)
        ys.append(d.y);ns.append(d.n);genes.append(dict(gene_id=d.gene_id,snp_id="2_"+str(k*1000000+1)+"_A_C"))
    arrays=np.asarray(ys),np.asarray(ns),pd.DataFrame(genes),meta
    records=[train_record(k,arrays,pilot=k<min(training_genes,40)) for k in range(training_genes)]
    rng=np.random.default_rng(seed_for(seed,"expression"))
    # Synthetic total-expression PC has donor-specific noisy location and scale.
    shared_rng=np.random.default_rng(seed_for(meta.attrs["latent_seed"],"clock_truth"))
    shift=shared_rng.normal(0,.15,len(levels));speed=np.exp(shared_rng.normal(0,.2,len(levels)))
    x=(meta.state.to_numpy()-shift[meta.donor])/speed[meta.donor]+rng.normal(0,.1,len(meta))
    clock=clocks(meta,np.column_stack([x,rng.normal(size=len(x))]))
    art=make_fold(records,levels,clock)
    weights={}
    for donor in levels:
        sel=meta.donor.to_numpy()==donor
        mags=[]
        for block in (1,2,3):
            d=generate("F",coverage,0.,seed_for(seed,"flanking",int(donor),block),meta,gene="flank",chromosome="1",position=block*10000000)
            # Target block is never used as an emission.
            mags.append(float(abs((d.y[sel].sum()+.5)/(d.n[sel].sum()+1)-.5)))
        weights[str(donor)]=max(.05,1-hmm_weights(mags,[1,2,3],2,.08,.35))
    art["segment_weights"]={"1:2":weights}
    art["training_seed"]=seed;art["training_gene_count"]=training_genes
    return meta,art
