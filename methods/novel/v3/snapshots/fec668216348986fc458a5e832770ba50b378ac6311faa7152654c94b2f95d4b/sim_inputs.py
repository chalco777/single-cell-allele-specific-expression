"""Freeze identical synthetic26-feature inputs for all novel/native competitors."""
import os,json
from pathlib import Path
import numpy as np
import pandas as pd
from .simulation import metadata,generate
from .run import seed_for
from .persistence import atomic,digest,locked
def freeze(out,coverage,generator,chunk,seed,source):
    folder=Path(out)/"inputs"/("coverage_"+str(coverage))/generator/("chunk_"+str(chunk).zfill(4))
    folder.mkdir(parents=True,exist_ok=True);manifest=folder/"manifest.json"
    with locked(folder/"input.lock",blocking=True):
        config=dict(coverage=coverage,generator=generator,chunk=chunk,seed=seed,source=source)
        if manifest.exists():
            m=json.loads(manifest.read_text())
            if m["config"]!=config:raise ValueError("Synthetic input provenance changed")
            return folder
        ys=[];ns=[];genes=[];truth=[]
        for family in (2*chunk,2*chunk+1):
            meta=metadata(seed_for(seed,"meta",family))
            for within,effect in enumerate([0.]*10+[.25,.5,.8]):
                name="family_"+str(family)+"_feature_"+str(within);eff=0. if generator in ("variance_only","capture_confounded") else effect
                d=generate(generator,coverage,eff,seed_for(seed,generator,coverage,family,within),meta,name)
                ys.append(d.y);ns.append(d.n);genes.append(dict(gene_id=name,snp_id="1_20000000_A_C"))
                truth.append(dict(gene_id=name,truth_effect=eff,family=family))
        # Each family's full metadata is identical for the main design; independent capture can differ.
        # To retain family-specific capture, store separate13-feature inputs instead of falsely sharing cells.
        for offset,family in enumerate((2*chunk,2*chunk+1)):
            sub=folder/("family_"+str(family));sub.mkdir(exist_ok=True)
            meta=metadata(seed_for(seed,"meta",family));meta["cell_id"]=np.arange(len(meta))
            aa=np.asarray(ys[offset*13:(offset+1)*13]);nn=np.asarray(ns[offset*13:(offset+1)*13])
            np.savez_compressed(sub/"counts.tmp.npz",A=aa,D=nn);os.replace(sub/"counts.tmp.npz",sub/"counts.npz")
            meta.to_csv(sub/"cells.tsv",sep="\t",index=False);pd.DataFrame(genes[offset*13:(offset+1)*13]).to_csv(sub/"genes.tsv",sep="\t",index=False)
            pd.DataFrame(truth[offset*13:(offset+1)*13]).to_csv(sub/"truth.tsv",sep="\t",index=False)
            np.savetxt(sub/"A.tsv.gz",aa,fmt="%d",delimiter="\t");np.savetxt(sub/"D.tsv.gz",nn,fmt="%d",delimiter="\t")
            atomic(sub/"manifest.json",dict(config=config,family=family,counts_sha256=digest(sub/"counts.npz"),cells_sha256=digest(sub/"cells.tsv")))
        atomic(manifest,dict(config=config,families=[2*chunk,2*chunk+1]))
        return folder
