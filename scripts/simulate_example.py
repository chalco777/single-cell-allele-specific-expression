"""Generate a deterministic example from one of the actual benchmark mechanisms."""
import argparse,hashlib,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
from methods.novel.v3.simulation import GENERATORS,metadata,generate
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generator",choices=GENERATORS,default="I")
    p.add_argument("--coverage",type=int,choices=[3,10,30],default=10)
    p.add_argument("--effect",type=float,choices=[0,.25,.5,.8],default=.5)
    p.add_argument("--seed",type=int,default=20261102)
    p.add_argument("--output",default="results/recomputed/simulation_example")
    a=p.parse_args()
    if a.generator in ("variance_only","capture_confounded") and a.effect!=0:
        p.error("All-null stress generators require --effect 0.")
    out=ROOT/a.output/(a.generator+"_coverage"+str(a.coverage)+"_effect"+str(a.effect));out.mkdir(parents=True,exist_ok=False)
    meta=metadata(a.seed);d=generate(a.generator,a.coverage,a.effect,a.seed,meta)
    np.savez_compressed(out/"counts.npz",A=d.y[None,:],D=d.n[None,:])
    meta.to_csv(out/"cells.tsv",sep="\t",index=False)
    (out/"truth.json").write_text(json.dumps(dict(generator=a.generator,coverage=a.coverage,effect=a.effect,seed=a.seed,
        counts_sha256=hashlib.sha256((out/"counts.npz").read_bytes()).hexdigest()),indent=2)+"\n")
    print(out)
if __name__=="__main__":main()
