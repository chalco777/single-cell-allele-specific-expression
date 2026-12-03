"""Atomic, hash-checked chunks and OS-held exclusive locks (released on process death)."""
import contextlib,fcntl,hashlib,json,os,tempfile
from pathlib import Path
import numpy as np

def clean(x):
    if isinstance(x,dict):return {str(k):clean(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [clean(v) for v in x]
    if isinstance(x,np.ndarray):return clean(x.tolist())
    if isinstance(x,(np.integer,)):return int(x)
    if isinstance(x,(float,np.floating)):return float(x) if np.isfinite(x) else None
    if isinstance(x,np.bool_):return bool(x)
    return x

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def fingerprint(x):return hashlib.sha256(json.dumps(clean(x),sort_keys=True,allow_nan=False).encode()).hexdigest()
def atomic(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix=path.name+".",suffix=".tmp",dir=path.parent)
    try:
        with os.fdopen(fd,"w") as f:
            json.dump(clean(value),f,sort_keys=True,allow_nan=False);f.write("\n");f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

@contextlib.contextmanager
def locked(path,blocking=False):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open("a+") as f:
        try:fcntl.flock(f,fcntl.LOCK_EX|(0 if blocking else fcntl.LOCK_NB))
        except BlockingIOError:raise RuntimeError("Output already locked: "+str(path))
        f.seek(0);f.truncate();f.write(json.dumps({"pid":os.getpid(),"job":os.getenv("SLURM_JOB_ID")}));f.flush()
        try:yield
        finally:fcntl.flock(f,fcntl.LOCK_UN)

def saved_chunk(path,provenance,genes):
    path=Path(path)
    if not path.exists():return None
    x=json.loads(path.read_text())
    if x["provenance"]!=provenance or x["gene_ids"]!=list(genes):raise ValueError("Frozen chunk provenance mismatch: "+str(path))
    if len(x["rows"])!=len(genes) or [r["gene_id"] for r in x["rows"]]!=list(genes):raise ValueError("Incomplete/foreign chunk")
    return x["rows"]
