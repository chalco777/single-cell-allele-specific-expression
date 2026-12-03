"""Resumable v3 common CLI. Final real inference is gated, smoke is explicitly development."""
import argparse,json,hashlib,time,os,resource
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from . import MODELS
from .persistence import atomic,digest,fingerprint,locked,saved_chunk
from .data import ROOT,PRIMARY,load_input,gene_input,prepare,learn
from .models import fit

def source_hash():
    return fingerprint({str(p.relative_to(ROOT)):digest(p) for p in sorted((ROOT/"methods/novel/v3").glob("*.py"))})
def seed_for(*parts):return int.from_bytes(hashlib.sha256("|".join(map(str,parts)).encode()).digest()[:8],"little")%(2**32-1)

class LazyStatePermutations:
    def __init__(self,meta,indices,b,seed):
        self.t=meta.state.to_numpy();self.donor=meta.donor.to_numpy();self.indices=np.asarray(indices);self.maximum=b;self.seed=seed
        self.blocks=[np.flatnonzero(self.donor==i) for i in np.unique(self.donor)]
    def __getitem__(self,k):
        rng=np.random.default_rng(seed_for(self.seed,"global",k));perm=np.arange(len(self.t))
        for idx in self.blocks:perm[idx]=rng.permutation(idx)
        return self.t[perm[self.indices]]
def state_permutations(meta,indices,b,seed,lazy=False):
    obj=LazyStatePermutations(meta,indices,b,seed)
    return obj if lazy else np.asarray([obj[k] for k in range(b)])

def execute(args):
    arrays=load_input(args.secondary);a,n,g,m=arrays
    ids=list(range(args.chunk*25,min(len(g),(args.chunk+1)*25)))
    if args.smoke:ids=np.linspace(0,len(g)-1,20,dtype=int).tolist()
    if args.limit:ids=ids[:args.limit]
    base=ROOT/"benchmarks/results/cuomo_day0_day3_v3" if args.secondary else PRIMARY
    output=base/(({"software":"smoke","full":"smoke_full","analytic":"smoke_analytic"}[args.smoke_label]) if args.smoke else "models")/args.model
    output.mkdir(parents=True,exist_ok=True)
    if not args.smoke:
        gate=ROOT/"simulations/results/v3_calibration/confirmation/gate.json"
        if not gate.exists() or json.loads(gate.read_text()).get("models",{}).get(args.model)!="pass":raise RuntimeError("No completed confirmatory calibration gate")
        selection=json.loads(gate.read_text())["selected_routes"][args.model]["route"].split("/")
        args.scheme,args.engine=selection[0],selection[1]
        if args.resamples<99999:raise RuntimeError("Final real inference requires >=99999 resamples")
    inputpath=ROOT/"data/processed/cuomo/benchmark_day0_day3" if args.secondary else PRIMARY/"input"
    provenance=dict(source=source_hash(),protocol=digest(ROOT/"benchmarks/PROTOCOL_v3.md"),input=digest(inputpath/"counts.npz"),
        model=args.model,engine=args.engine,scheme=args.scheme,resamples=args.resamples,smoke=args.smoke,secondary=args.secondary,seed=args.seed,limit_cells=args.limit_cells)
    genes=g.gene_id.iloc[ids].tolist();path=output/("chunk_"+str(args.chunk).zfill(4)+".json")
    # Per-chunk lock permits separate nonoverlapping array tasks; same model/chunk cannot overlap.
    with locked(output/("chunk_"+str(args.chunk).zfill(4)+".lock")):
        if saved_chunk(path,provenance,genes) is not None:print("Already complete",path);return
        rows=[]
        for index in ids:
            gene_path=output/("gene_"+str(g.iloc[index].gene_id)+".json")
            if gene_path.exists():
                saved=json.loads(gene_path.read_text())
                if saved["provenance"]!=provenance:raise ValueError("Saved gene provenance mismatch")
                rows.append(saved["row"]);continue
            d=gene_input(index,arrays,limit_cells=args.limit_cells if args.smoke else None)
            art=json.loads((PRIMARY/"artifacts"/("fold_"+d.chromosome+".json")).read_text())
            # F cannot fabricate weights for heldout donors. Full-cohort F remains unavailable until independent weights exist.
            perm=state_permutations(m,d.cell_index,args.resamples,args.seed,lazy=True) if args.model!="H" else None
            cp=output/("partial_"+provenance["source"][:12]+"_"+d.gene_id+".json")
            row=fit(d,args.model,art,resamples=args.resamples,seed=seed_for(args.seed,d.gene_id),
                permutation_states=perm,resampling="parametric" if args.model=="H" else args.scheme,checkpoint=cp,engine="benchmark" if args.smoke else args.engine)
            row["ncell"]=len(d.y);row["ndonor"]=len(np.unique(d.donor))
            row["peak_rss"]=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;row["rss_units"]="bytes" if os.uname().sysname=="Darwin" else "KiB"
            rows.append(row)
            # Every gene row committed separately too: an interrupted chunk does not lose completed fits.
            atomic(output/("gene_"+d.gene_id+".json"),dict(provenance=provenance,row=row))
            print(args.model,d.gene_id,row["status"],row.get("pvalue"),flush=True)
        atomic(path,dict(provenance=provenance,gene_ids=genes,rows=rows))
    print("Chunk complete",path,flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("phase",choices=["prepare","learn","fit"])
    p.add_argument("--model",choices=MODELS,default="A");p.add_argument("--chunk",type=int,default=0)
    p.add_argument("--limit",type=int);p.add_argument("--limit-cells",type=int);p.add_argument("--resamples",type=int,default=199)
    p.add_argument("--scheme",choices=["permutation","parametric_fixed","parametric"],default="permutation");p.add_argument("--engine",choices=["auto","analytic","sequential"],default="auto");p.add_argument("--smoke-label",choices=["software","full","analytic"],default="software");p.add_argument("--seed",type=int,default=20261101);p.add_argument("--secondary",action="store_true");p.add_argument("--smoke",action="store_true")
    a=p.parse_args()
    if a.phase=="prepare":prepare()
    elif a.phase=="learn":learn()
    else:execute(a)
if __name__=="__main__":main()
