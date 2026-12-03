"""Audit and convert the complete supplied Cuomo SNP tables, preserving raw files."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import tarfile
import time

import numpy as np
import pandas as pd
from scipy import sparse

ROOT=Path(__file__).resolve().parents[1]
RAW=ROOT/"data/raw/zenodo_3625024"
OUT=ROOT/"data/processed/cuomo"
SOURCE=OUT/"source_counts/ase_aggregated_by_donor_open_access_lines"
CACHE=OUT/"line_cache"


def convert_line(path_string):
    path=Path(path_string); line=path.name.split(".ase.")[0]
    target=CACHE/(line+".npz")
    if target.exists(): return line
    dtypes={c:np.float32 for c in path.open().readline().rstrip("\n").split("\t")[1:]}
    a=pd.read_csv(path,sep="\t",index_col=0,dtype=dtypes)
    n=pd.read_csv(path.with_name(path.name.replace("altcount","totalcount")),sep="\t",index_col=0,dtype=dtypes)
    if not a.index.equals(n.index) or not a.columns.equals(n.columns) or a.index.has_duplicates or a.columns.has_duplicates:
        raise ValueError(f"Unmatched/duplicate SNP or cell axis in {line}")
    av=a.to_numpy(); nv=n.to_numpy()
    if np.any(np.isnan(av)&np.isfinite(nv)&(nv>0)):
        raise ValueError(f"Missing ALT despite positive total in {line}")
    av=np.nan_to_num(av,nan=0.); nv=np.nan_to_num(nv,nan=0.)
    if np.any(av<0) or np.any(nv<av) or np.any(nv!=np.floor(nv)) or np.any(av!=np.floor(av)):
        raise ValueError(f"Invalid integer counts in {line}")
    nn=sparse.coo_matrix(nv.astype(np.int32)); aa=sparse.coo_matrix(av.astype(np.int32))
    np.savez_compressed(target,snp=a.index.to_numpy(dtype=str),cell=a.columns.to_numpy(dtype=str),shape=nn.shape,
                        nrow=nn.row,ncol=nn.col,nvalue=nn.data,arow=aa.row,acol=aa.col,avalue=aa.data)
    return line


def annotation(path):
    intervals={}; names={};types={}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            if line.startswith("#"):continue
            v=line.rstrip().split("\t")
            if v[2]!="gene" or "_" in v[0]:continue
            chrom=v[0].removeprefix("chr")
            attrs=dict(re.findall(r'(\w+) "([^"]+)"',v[8]))
            gene=attrs["gene_id"].split(".")[0]
            intervals.setdefault(chrom,[]).append((int(v[3]),int(v[4]),gene))
            names[gene]=attrs.get("gene_name",gene);types[gene]=attrs.get("gene_type","")
    index={}
    for chrom,rows in intervals.items():
        rows=sorted(rows); starts=np.array([x[0] for x in rows]);ends=np.array([x[1] for x in rows])
        index[chrom]=(rows,starts,np.maximum.accumulate(ends))
    def lookup(variant):
        chrom,pos,ref,alt=variant.split("_"); pos=int(pos)
        if chrom not in index:return ""
        rows,starts,prefix=index[chrom]; j=np.searchsorted(starts,pos,side="right")-1;found=set()
        while j>=0 and prefix[j]>=pos:
            if rows[j][1]>=pos:found.add(rows[j][2])
            j-=1
        return next(iter(found)) if len(found)==1 else ""
    return lookup,names,types


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--counts-only",action="store_true",help="Build SNP count matrices; gene annotation can be resumed separately")
    args=parser.parse_args(); began=time.perf_counter()
    OUT.mkdir(exist_ok=True);CACHE.mkdir(exist_ok=True)
    if not SOURCE.exists():
        with tarfile.open(RAW/"ase_aggregated_by_donor_open_access_lines.tar.gz") as tar:
            tar.extractall(OUT/"source_counts",filter="data")
    paths=sorted(SOURCE.glob("*.altcount.tsv"))
    if not paths:raise ValueError("No actual allele tables")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,line in enumerate(pool.map(convert_line,map(str,paths)),1):print(f"cached {i}/{len(paths)} {line}",flush=True)
    meta=pd.read_csv(RAW/"cell_metadata_cols.tsv",sep="\t",low_memory=False).set_index("cell_name",drop=False)
    cells=set();snps=set()
    for path in paths:
        d=np.load(CACHE/(path.name.split(".ase.")[0]+".npz"),allow_pickle=False)
        cells.update(d["cell"]);snps.update(d["snp"])
    missing=cells-set(meta.index)
    pd.DataFrame({"cell_id":sorted(missing),"reason":"absent from published filtered cell metadata"}).to_csv(OUT/"excluded_cells.tsv",sep="\t",index=False)
    cells=np.array(sorted(cells&set(meta.index)));snps=np.array(sorted(snps))
    meta=meta.loc[cells].copy()
    cellidx={v:i for i,v in enumerate(cells)};snpidx={v:i for i,v in enumerate(snps)}
    donors=np.sort(meta.donor.unique()); donoridx={v:i for i,v in enumerate(donors)}
    nr=[];nc=[];nv=[];ar=[];ac=[];av=[];hr=[];hc=[];line_audit=[];seen_cells=set()
    for path in paths:
        line=path.name.split(".ase.")[0];d=np.load(CACHE/(line+".npz"),allow_pickle=False)
        ri=np.array([snpidx[v] for v in d["snp"]]);ci=np.array([cellidx.get(v,-1) for v in d["cell"]])
        m=meta.loc[d["cell"][ci>=0]]
        if m.empty:continue
        source_donor=line.split("-")[1].split("_")[0]
        if m.donor.nunique()!=1 or m.donor.iloc[0]!=source_donor:raise ValueError(f"Biological-donor metadata mismatch: {line}")
        if seen_cells.intersection(m.index):raise ValueError(f"Cell occurs in multiple source line tables: {line}")
        seen_cells.update(m.index)
        line_audit.append({"source_line":line,"metadata_lines":";".join(sorted(m.donor_long_id.unique())),"biological_donor":source_donor,"cells":len(m)})
        nk=ci[d["ncol"]]>=0;ak=ci[d["acol"]]>=0
        nr.append(ri[d["nrow"]][nk]);nc.append(ci[d["ncol"]][nk]);nv.append(d["nvalue"][nk])
        ar.append(ri[d["arow"]][ak]);ac.append(ci[d["acol"]][ak]);av.append(d["avalue"][ak])
        hr.append(ri);hc.append(np.full(len(ri),donoridx[m.donor.iloc[0]]))
    n=sparse.coo_matrix((np.concatenate(nv),(np.concatenate(nr),np.concatenate(nc))),shape=(len(snps),len(cells))).tocsr()
    pd.DataFrame(line_audit).to_csv(OUT/"line_identifier_audit.tsv",sep="\t",index=False)
    a=sparse.coo_matrix((np.concatenate(av),(np.concatenate(ar),np.concatenate(ac))),shape=n.shape).tocsr()
    het=sparse.coo_matrix((np.ones(sum(map(len,hr)),dtype=bool),(np.concatenate(hr),np.concatenate(hc))),shape=(len(snps),len(donors))).tocsr()
    sparse.save_npz(OUT/"snp_total.npz",n);sparse.save_npz(OUT/"snp_alt.npz",a);sparse.save_npz(OUT/"source_het_mask.npz",het)
    pd.DataFrame({"snp_id":snps}).to_csv(OUT/"snps.tsv",sep="\t",index=False)
    meta.to_csv(OUT/"cells.tsv",sep="\t",index=False)
    stat=pd.DataFrame({"snp_id":snps,"total_molecules":np.asarray(n.sum(1)).ravel(),
                       "informative_cells":np.diff(n.indptr),"source_het_donors":np.asarray(het.sum(1)).ravel()})
    # Count independent donors with coverage, and the original strict entry criterion.
    donor_onehot=sparse.csr_matrix((np.ones(len(cells),dtype=np.int32),(np.arange(len(cells)),[donoridx[v] for v in meta.donor])),shape=(len(cells),len(donors)))
    n_by_donor=n@donor_onehot
    stat["covered_donors"]=np.diff(n_by_donor.indptr)
    good=[];relaxed=[]
    ndays={};cdays={}
    positive=n.copy();positive.data=np.ones_like(positive.data)
    for day in ["day0","day1","day2","day3"]:
        mapping=donor_onehot.multiply((meta.day.to_numpy()==day)[:,None]).tocsr()
        ndays[day]=(n@mapping).toarray();cdays[day]=(positive@mapping).toarray()
    strict=(cdays["day0"]>=10)&(cdays["day3"]>=10)&((ndays["day0"]+ndays["day3"])>=100)
    stat["strict_contrast_donors"]=strict.sum(1)
    stat["paired_day0_day3_donors"]=((cdays["day0"]>=1)&(cdays["day3"]>=1)).sum(1)
    stat.to_csv(OUT/"snp_coverage.tsv.gz",sep="\t",index=False)
    rng=np.random.default_rng(20261029); shuffled=rng.permutation(donors)
    training=set(shuffled[:int(.7*len(donors))]);meta["split"]=np.where(meta.donor.isin(training),"training","heldout")
    meta.to_csv(OUT/"cells.tsv",sep="\t",index=False)
    qc={"source_lines":len(paths),"independent_donors":len(donors),"cells":len(cells),"snps":len(snps),
        "allele_informative_read_snp_observations":int(n.sum()),"nonzero_cell_snp_pairs":int(n.nnz),
        "metadata_cells":36044,"excluded_no_metadata":len(missing),"snps_strict_20donor_1000molecules":int(((stat.strict_contrast_donors>=20)&(stat.total_molecules>=1000)).sum()),
        "snps_20donor_100cells_1000molecules":int(((stat.covered_donors>=20)&(stat.informative_cells>=100)&(stat.total_molecules>=1000)).sum()),
        "train_donors":len(training),"heldout_donors":len(donors)-len(training),"seconds":time.perf_counter()-began,
        "genotype_provenance":"Study-supplied heterozygous-SNP allele tables; original donor VCF not yet acquired; no regulatory phasing inferred",
        "raw_archive_sha256":hashlib.sha256((RAW/"ase_aggregated_by_donor_open_access_lines.tar.gz").read_bytes()).hexdigest()}
    (OUT/"QC.json").write_text(json.dumps(qc,indent=2)+"\n");print(json.dumps(qc,indent=2),flush=True)
    if args.counts_only:return
    finish_genes(n,a,meta,stat)


def finish_genes(n,a,meta,stat):
    import pyBigWig
    lookup,names,types=annotation(ROOT/"data/raw/resources/gencode.v44lift37.annotation.gtf.gz")
    candidate=stat[(stat.covered_donors>=20)&(stat.informative_cells>=100)&(stat.total_molecules>=1000)].copy()
    candidate["gene_id"]=[lookup(v) for v in candidate.snp_id]
    bw=pyBigWig.open(str(ROOT/"data/raw/resources/wgEncodeCrgMapabilityAlign75mer.bigWig"))
    def map_score(v):
        chrom,pos,ref,alt=v.split("_");pos=int(pos)
        try:return bw.values("chr"+chrom,pos-1,pos)[0]
        except RuntimeError:return np.nan
    candidate["mappability75"]=[map_score(v) for v in candidate.snp_id];bw.close()
    candidate.to_csv(OUT/"candidate_snp_annotation.tsv.gz",sep="\t",index=False)
    annotated=candidate[(candidate.gene_id!="")&(candidate.mappability75>=.999999)].copy()
    annotated["priority_strict"]=(annotated.strict_contrast_donors>=20).astype(int)
    # Gene-wide primary unit: one coverage-selected transcribed SNP, without allele-ratio selection.
    selected=annotated.sort_values(["priority_strict","total_molecules","snp_id"],ascending=[False,False,True]).drop_duplicates("gene_id")
    selected["gene_name"]=selected.gene_id.map(names);selected["gene_type"]=selected.gene_id.map(types)
    selected["strict_eligible"]=(selected.strict_contrast_donors>=20)&(selected.total_molecules>=1000)
    selected["broad_eligible"]=(selected.covered_donors>=20)&(selected.informative_cells>=100)&(selected.total_molecules>=1000)
    indices=selected.index.to_numpy()
    selected.reset_index(drop=True).to_csv(OUT/"genes.tsv",sep="\t",index=False)
    sparse.save_npz(OUT/"gene_total.npz",n[indices]);sparse.save_npz(OUT/"gene_alt.npz",a[indices])
    print('genes',len(selected),'strict',int(selected.strict_eligible.sum()),'broad',int(selected.broad_eligible.sum()),flush=True)


if __name__=="__main__":main()
