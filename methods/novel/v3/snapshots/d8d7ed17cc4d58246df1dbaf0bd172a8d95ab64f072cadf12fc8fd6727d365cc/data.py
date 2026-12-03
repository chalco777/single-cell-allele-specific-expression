"""Frozen common inputs and chromosome-excluded training artifacts."""
import json,os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import logit
from .null import GeneInput,MarginalNull
from .features import clocks,make_fold,hmm_weights
from .persistence import atomic,digest,fingerprint,locked
ROOT=Path(__file__).resolve().parents[3]
PRIMARY=ROOT/"benchmarks/results/cuomo_pseudotime"

def prepare():
    out=PRIMARY/"input";out.mkdir(parents=True,exist_ok=True)
    with locked(out/"prepare.lock"):
        if (out/"manifest.json").exists():verify(out);return
        p=ROOT/"data/processed/cuomo";g=pd.read_csv(p/"benchmark_day0_day3/genes.tsv",sep="\t")
        full=pd.read_csv(p/"genes.tsv",sep="\t");meta=pd.read_csv(p/"cells.tsv",sep="\t")
        use=np.isfinite(meta.pseudo.to_numpy(float));ix=np.flatnonzero(use);m=meta.loc[use].copy().reset_index(drop=True)
        if len(g)!=2707:raise ValueError("Frozen universe changed")
        rows=pd.Index(full.gene_id).get_indexer(g.gene_id)
        if np.any(rows<0):raise ValueError("Missing genes")
        a=sparse.load_npz(p/"gene_alt.npz")[rows].tocsr();n=sparse.load_npz(p/"gene_total.npz")[rows].tocsr()
        sec=np.load(p/"benchmark_day0_day3/counts.npz")["D"];sm=pd.read_csv(p/"benchmark_day0_day3/cells.tsv",sep="\t")
        levels=np.sort(meta.donor.unique());ids=pd.Categorical(meta.donor,categories=levels).codes
        dm=sparse.csr_matrix((np.ones(len(ids)),(np.arange(len(ids)),ids)),shape=(len(ids),len(levels)))
        aa=(a@dm).toarray();nn=(n@dm).toarray();ratio=np.divide(aa,nn,out=np.full(aa.shape,np.nan),where=nn>0);bad=(ratio<.02)|(ratio>.98)
        ao=a[:,ix].toarray().astype(np.int32);no=n[:,ix].toarray().astype(np.int32)
        for k in range(len(g)):
            allowed=set(sm.donor[sec[k]>0]);mask=bad[k,ids[use]]|~m.donor.isin(allowed).to_numpy();ao[k,mask]=0;no[k,mask]=0
        cap=-m.log10_total_counts_ERCC.to_numpy(float);m["capture"]=np.nan_to_num((cap-np.nanmean(cap))/np.nanstd(cap))
        m["group"]=m.day.str.replace("day","").astype(int);t=m.pseudo.to_numpy(float);m["state"]=(t-t.min())/(t.max()-t.min());m["source_index"]=ix
        m.to_csv(out/"cells.tsv",sep="\t",index=False);g.to_csv(out/"genes.tsv",sep="\t",index=False)
        np.savez_compressed(out/"counts.tmp.npz",A=ao,D=no);os.replace(out/"counts.tmp.npz",out/"counts.npz")
        np.savetxt(out/"A.tsv.gz",ao,fmt="%d",delimiter="\t");np.savetxt(out/"D.tsv.gz",no,fmt="%d",delimiter="\t")
        atomic(out/"manifest.json",dict(genes=len(g),cells=len(m),excluded_missing_pseudo=int((~use).sum()),
            counts_sha256=digest(out/"counts.npz"),cells_sha256=digest(out/"cells.tsv"),genes_sha256=digest(out/"genes.tsv"),
            frozen_genes_sha256=digest(p/"benchmark_day0_day3/genes.tsv"),protocol_sha256=digest(ROOT/"benchmarks/PROTOCOL_v3.md")))
        print("Prepared",len(g),"genes",len(m),"cells",flush=True)

def verify(path):
    path=Path(path);v=json.loads((path/"manifest.json").read_text())
    for k in ("counts","cells","genes"):
        if digest(path/(k+(".npz" if k=="counts" else ".tsv")))!=v[k+"_sha256"]:raise ValueError("Input hash changed: "+k)
    return v

def load_input(secondary=False):
    p=ROOT/"data/processed/cuomo/benchmark_day0_day3" if secondary else PRIMARY/"input"
    z=np.load(p/"counts.npz");g=pd.read_csv(p/"genes.tsv",sep="\t");m=pd.read_csv(p/"cells.tsv",sep="\t")
    if secondary:m["state"]=m.group.astype(float);m["source_index"]=np.arange(len(m))
    return z["A"],z["D"],g,m

def gene_input(index,arrays=None,secondary=False,training=False,limit_cells=None):
    a,n,g,m=load_input(secondary) if arrays is None else arrays;keep=n[index]>0
    if training:keep &= m.split.eq("training").to_numpy()
    ix=np.flatnonzero(keep)
    if limit_cells and len(ix)>limit_cells:ix=ix[np.linspace(0,len(ix)-1,limit_cells,dtype=int)]
    r=g.iloc[index];s=str(r.snp_id).split("_")
    line=m.donor_long_id.to_numpy()[ix] if "donor_long_id" in m else m.donor.to_numpy()[ix]
    return GeneInput(str(r.gene_id),a[index,ix],n[index,ix],m.donor.to_numpy()[ix],m.state.to_numpy()[ix],
        m.capture.to_numpy()[ix],m.day.to_numpy()[ix],ix,str(s[0]),int(s[1]),line)

def train_record(index,arrays,pilot=False):
    d=gene_input(index,arrays,training=True,limit_cells=1000)
    if len(d.y)<50:raise ValueError("Too few training cells")
    levels=np.sort(arrays[3].donor.unique());eta=logit((d.y+.5)/(d.n+1));w=d.n/(1+d.n/20);rr=eta.copy()
    for donor in np.unique(d.donor):
        keep=d.donor==donor;rr[keep]-=np.average(eta[keep],weights=w[keep])
    bins=np.minimum(11,(d.state*12).astype(int))
    profile=[float(np.average(rr[bins==k],weights=w[bins==k])) if np.any(bins==k) else 0 for k in range(12)]
    disp=[float(np.mean(rr[bins==k]**2)) if np.any(bins==k) else 0 for k in range(12)]
    slopes=[]
    for donor in levels:
        keep=d.donor==donor
        if sum(keep)<5:slopes.append(0.);continue
        tt=d.state[keep]-np.average(d.state[keep],weights=w[keep]);slopes.append(float(np.sum(tt*rr[keep]*w[keep])/max(np.sum(tt*tt*w[keep]),1e-6)))
    end=(d.y==0)|(d.y==d.n);x=np.column_stack([np.ones(len(end)),d.capture])
    from scipy.optimize import minimize
    from scipy.special import expit
    def obj(beta):
        pred=expit(x@beta);return float(np.sum(np.logaddexp(0,x@beta)-end*(x@beta))+.5*np.sum(beta**2)),x.T@(pred-end)+beta
    bb=minimize(obj,[-2.,0.],jac=True,method="BFGS").x
    rec=dict(gene_id=d.gene_id,chromosome=d.chromosome,position=d.position,profile=profile,dispersion=disp,slopes=slopes,endpoint=bb.tolist(),pilot=None)
    if pilot:
        fit=MarginalNull(d).fit()
        if fit.diagnostics["success"]:rec["pilot"]=dict(coverage=float(d.n.mean()),theta=[float(fit.theta[1]),float(2*fit.theta[2])],gene_id=d.gene_id)
        else:rec["pilot_error"]=fit.diagnostics
    return rec

def learn():
    folder=PRIMARY/"artifacts";folder.mkdir(parents=True,exist_ok=True)
    with locked(folder/"learn.lock"):
        arrays=load_input();a,n,g,m=arrays;levels=np.sort(m.donor.unique());manifest=verify(PRIMARY/"input")
        chrom=g.snp_id.str.split("_").str[0].to_numpy();training=folder/"training";training.mkdir(exist_ok=True)
        records=[]
        for k in range(min(500,len(g))):
            path=training/(str(k).zfill(5)+".json")
            if path.exists():rec=json.loads(path.read_text())
            else:rec=train_record(k,arrays,pilot=k<180);atomic(path,rec)
            records.append(rec)
            if (k+1)%25==0:print("Learning",k+1,"/",min(500,len(g)),flush=True)
        pca=np.load(ROOT/"data/processed/cuomo/expression_pca.npz")["X_pca"][m.source_index.to_numpy()];clock=clocks(m,pca)
        blocks=np.array([int(s.split("_")[1])//10000000 for s in g.snp_id]);segment={}
        for cc in np.unique(chrom):
            bs=np.unique(blocks[chrom==cc])
            for block in bs:segment[str(cc)+":"+str(block)]={}
            for line in np.sort(m.donor_long_id.unique()):
                cols=np.flatnonzero((m.donor_long_id==line))
                if len(cols)<10:continue
                donor=str(m.loc[cols[0],"donor"]);mags=[]
                for block in bs:
                    rr=np.flatnonzero((chrom==cc)&(blocks==block));ys=a[np.ix_(rr,cols)].sum(axis=1);ns=n[np.ix_(rr,cols)].sum(axis=1);valid=ns>=20
                    mags.append(float(np.median(np.abs((ys[valid]+.5)/(ns[valid]+1)-.5))) if valid.any() else .1)
                if len(bs)<2:continue
                for block in bs:
                    rho=hmm_weights(mags,bs,block,.08,.35);key=str(cc)+":"+str(block)
                    segment[key][donor]=min(segment[key].get(donor,1.),max(.05,1-rho))
        for cc in sorted(np.unique(chrom)):
            selected=[r for r in records if r["chromosome"]!=cc][:400];fold=make_fold(selected,levels,clock)
            trainset=set(m.loc[m.split=="training","donor"]);train=np.array([i in trainset for i in levels])
            donorpc=np.stack([np.mean(pca[m.donor==i,:5],axis=0) for i in levels]);x=np.column_stack([np.ones(len(levels)),donorpc])
            f=np.array([fold["factors"][str(i)] for i in levels]);coef=np.linalg.solve(x[train].T@x[train]+np.eye(x.shape[1]),x[train].T@f[train]);pred=x@coef
            for k,i in enumerate(levels):
                if not train[k]:fold["factors"][str(i)]=pred[k].tolist()
            fold.update(segment_weights={key:value for key,value in segment.items() if key.split(":")[0]==cc},
                factor_heldout_prediction="ridge projection from independent donor total-expression PCA",
                input_manifest=manifest,target_chromosome=str(cc),training_donors=sorted(trainset))
            atomic(folder/("fold_"+str(cc)+".json"),fold)
        atomic(folder/"complete.json",dict(input_manifest=manifest,training_records=len(records),folds=sorted(np.unique(chrom).tolist())))
        print("Artifacts complete",flush=True)
