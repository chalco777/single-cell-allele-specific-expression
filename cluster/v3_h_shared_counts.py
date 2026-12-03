"""Frozen H_score_v1 on the identical saved seed-20261102 confirmation counts of every other model.

The H revision is NOT changed: the unchanged runner/model/protocol hashes are verified through
cluster.v3_h_score.config(). Inputs are the frozen confirmation counts in
simulations/results/v3_calibration/confirmation/inputs (written by methods/novel/v3/sim_inputs.py
for all competitors). Each feature is rebuilt with the same generate() call the Python models
used (so covariates are exactly theirs) and must equal the saved A/D matrices bit for bit after
the saved sha256 is verified; any mismatch stops the task before fitting.

Scope: only the 54 registered comparable scenarios (continuous state, 20 donors,
coverage 3/10/30 x 18 generators), 200 families x 13 features each. Same training artifacts,
same draws (CAL_DRAWS), same per-gene timeout and same routing as the fresh H confirmation.
"""
import argparse,glob,gzip,json,os,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import numpy as np
import cluster.v3_h_score as hs
from cluster.v3_h_score import p,h_score,bounded_fit
from methods.novel.v3.persistence import atomic,digest,locked,saved_chunk
from methods.novel.v3.run import seed_for
from methods.novel.v3.simulation import GENERATORS,generate
from methods.novel.v3.calibrate import family_artifact

OUT=ROOT/"simulations/results/v3_H_score/shared_counts"
REG=ROOT/"logs/v3/h_score_shared_counts.json"
ARCHIVE=ROOT/"logs/v3/H_legacy_null_archive"
INPUT_SEED=20261102
SCENARIOS=[(c,g) for c in (3,10,30) for g in GENERATORS]
EFFECTS=[0.]*10+[.25,.5,.8]
MULTIPLIER="H-score-shared-counts-multiplier"
assert [(c,g) for c,g,d,n in hs.STRATA[:54]]==SCENARIOS and all(d=="continuous" and n==20 for _,_,d,n in hs.STRATA[:54])


def family_inputs(cov,gen,family,source):
    chunk=family//2
    folder=p.CAL/"inputs"/f"coverage_{cov}"/gen/f"chunk_{chunk:04d}"
    expect=dict(coverage=cov,generator=gen,chunk=chunk,seed=INPUT_SEED,source=source)
    top=json.loads((folder/"manifest.json").read_text())
    if top["config"]!=expect or family not in top["families"]:raise RuntimeError(f"Frozen input manifest mismatch: {folder}")
    sub=folder/f"family_{family}";man=json.loads((sub/"manifest.json").read_text())
    if man["config"]!=expect or man["family"]!=family:raise RuntimeError(f"Frozen family manifest mismatch: {sub}")
    sha=digest(sub/"counts.npz")
    if sha!=man["counts_sha256"]:raise RuntimeError(f"Frozen counts sha256 mismatch: {sub}")
    with np.load(sub/"counts.npz") as z:A=z["A"];D=z["D"]
    if A.shape[0]!=13 or D.shape!=A.shape:raise RuntimeError(f"Unexpected frozen count shape: {sub}")
    meta,art=family_artifact(p.CAL,cov,family,INPUT_SEED,source)
    genes=[]
    for within,effect in enumerate(EFFECTS):
        name=f"family_{family}_feature_{within}"
        truth=0. if gen in ("variance_only","capture_confounded") else effect
        d=generate(gen,cov,truth,seed_for(INPUT_SEED,gen,cov,family,within),meta,name)
        if not (np.array_equal(d.y,A[within]) and np.array_equal(d.n,D[within])):
            raise RuntimeError(f"Rebuilt input differs from frozen counts: {sub} feature {within}")
        genes.append((name,truth,d))
    return art,sha,genes


def provenance(reg,cov,gen):
    return dict(revision=h_score.REVISION,revision_hash=reg["revision_hash"],base_source=reg["base_source"],
        coverage=cov,generator=gen,design="continuous",donors=20,
        input_namespace="legacy_confirmation_seed20261102",input_seed=INPUT_SEED,training_seed=INPUT_SEED,
        input_root=str((p.CAL/"inputs").relative_to(ROOT)),multiplier_namespace=MULTIPLIER,
        multiplier_seed=h_score.CONFIRMATION_SEED,maximum=h_score.CAL_DRAWS,
        runner_sha256=digest(Path(__file__)))


def task(index):
    reg=hs.config();cov,gen=SCENARIOS[index]
    out=OUT/f"coverage_{cov}"/gen;out.mkdir(parents=True,exist_ok=True)
    prov=provenance(reg,cov,gen)
    # Fail fast: verify all 200 frozen families before any fit.
    began=time.time()
    for family in range(200):family_inputs(cov,gen,family,reg["base_source"])
    print("H_SHARED_INPUTS_VERIFIED",index,cov,gen,"families",200,"seconds",round(time.time()-began,1),flush=True)
    for chunk in range(100):
        final=out/f"chunk_{chunk:04d}.json"
        names=[f"family_{f}_feature_{k}" for f in (2*chunk,2*chunk+1) for k in range(13)]
        with locked(out/f"chunk_{chunk:04d}.lock"):
            if saved_chunk(final,prov,names) is not None:continue
            rows=[]
            for family in (2*chunk,2*chunk+1):
                art,sha,genes=family_inputs(cov,gen,family,reg["base_source"])
                for within,(name,truth,d) in enumerate(genes):
                    path=out/f"row_{name}.json"
                    if path.exists():
                        saved=json.loads(path.read_text())
                        if saved["provenance"]!=prov:raise RuntimeError("Shared-count H provenance changed: "+str(path))
                        rows.append(saved["row"]);continue
                    row=bounded_fit((d,art,h_score.CAL_DRAWS,
                        seed_for(h_score.CONFIRMATION_SEED,MULTIPLIER,cov,gen,family,within),None,None,None))
                    row.update(truth_effect=truth,family=family,generator=gen,coverage=cov,design="continuous",donors=20,
                               input_counts_sha256=sha)
                    atomic(path,dict(provenance=prov,row=row));rows.append(row)
            atomic(final,dict(provenance=prov,gene_ids=names,rows=rows))
        print("H_SHARED_CHUNK",index,cov,gen,chunk,"done",flush=True)
    print("H_SHARED_DONE",index,cov,gen,flush=True)


def smoke():
    """One family of the first scenario: verify inputs and fit 13 features; nothing saved."""
    reg=hs.config();cov,gen=SCENARIOS[0]
    art,sha,genes=family_inputs(cov,gen,0,reg["base_source"])
    for within,(name,truth,d) in enumerate(genes):
        row=bounded_fit((d,art,h_score.CAL_DRAWS,seed_for(h_score.CONFIRMATION_SEED,MULTIPLIER,cov,gen,0,within),None,None,None))
        print("H_SHARED_SMOKE",name,truth,row["status"],row.get("pvalue"),round(row.get("seconds",0),2),flush=True)
    print("H_SHARED_SMOKE_DONE",sha,flush=True)


def archive_legacy_null():
    """Before deleting superseded legacy H real outputs, keep only what H_score_v1 depends on:
    per-gene observed-null fit time and the legacy provenance/hash of each source file.
    The reused null parameters themselves are already stored inside every H_score_v1 row."""
    ARCHIVE.mkdir(parents=True,exist_ok=True);summary=[]
    for kind,view in hs.CASES:
        folder=p.result_root(kind,view)/"models/H";genes={}
        for path in sorted(folder.glob("gene_*.json")):
            raw=path.read_bytes();x=json.loads(raw);r=x["row"];d=r.get("diagnostics") or {}
            genes[r["gene_id"]]=dict(null_seconds=d.get("null_seconds"),status=r.get("status"),
                artifact_hash=d.get("artifact_hash"),null=d.get("null"),provenance=x.get("provenance"),
                source_path=str(path.relative_to(ROOT)),source_sha256=__import__("hashlib").sha256(raw).hexdigest())
        dest=ARCHIVE/f"{kind}_{view}.json.gz"
        with gzip.open(dest.with_suffix(".tmp"),"wt") as f:json.dump(dict(kind=kind,view=view,legacy_folder=str(folder.relative_to(ROOT)),genes=genes),f)
        os.replace(dest.with_suffix(".tmp"),dest)
        new=hs.folder(kind,view);reused=[];missing=[]
        for path in sorted(new.glob("chunk_*.json")):
            for row in json.loads(path.read_text())["rows"]:
                if (row.get("diagnostics") or {}).get("observed_null_reused"):
                    reused.append(row["gene_id"])
                    if genes.get(row["gene_id"],{}).get("null_seconds") is None:missing.append(row["gene_id"])
        summary.append(dict(kind=kind,view=view,archived_genes=len(genes),H_score_v1_reused=len(reused),reused_without_archived_cost=len(missing),archive=str(dest.relative_to(ROOT)),archive_sha256=digest(dest)))
        print("H_LEGACY_ARCHIVE",kind,view,len(genes),"reused",len(reused),"missing_cost",len(missing),flush=True)
    atomic(ARCHIVE/"index.json",dict(created=time.time(),purpose="observed-null cost provenance for H_score_v1 real rows; legacy H outputs deleted afterwards",cases=summary))


def register(job):
    reg=hs.config()
    atomic(REG,dict(job=str(job),revision=h_score.REVISION,revision_hash=reg["revision_hash"],base_source=reg["base_source"],
        scenarios=len(SCENARIOS),families=200,features=13,input_namespace="legacy_confirmation_seed20261102",
        output=str(OUT.relative_to(ROOT)),runner_sha256=digest(Path(__file__)),submitted=time.time(),
        purpose="paired comparison of frozen H_score_v1 against all other models on identical counts; fresh seed20261104 strata 0-53 remain the independent H validation"))


def main():
    ap=argparse.ArgumentParser();ap.add_argument("stage",choices=["run","smoke","archive-legacy-null","register"]);ap.add_argument("--job")
    args=ap.parse_args();os.chdir(ROOT)
    if args.stage=="run":task(int(os.environ["SLURM_ARRAY_TASK_ID"]))
    elif args.stage=="smoke":smoke()
    elif args.stage=="archive-legacy-null":archive_legacy_null()
    else:register(args.job)
if __name__=="__main__":main()
