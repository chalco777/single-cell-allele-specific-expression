"""Inspect a candidate Zenodo record and optionally download explicitly named files.

No candidate is promoted to a selected valid benchmark dataset by this script.
Raw files are never overwritten; failures leave no purported complete download.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import tempfile
import urllib.request
import urllib.error

ROOT = Path(__file__).resolve().parents[1]


def retrieve(url, path, expected_size, expected_checksum, remaining):
    if path.exists():
        algorithm, checksum = expected_checksum.split(":",1)
        source_hash, sha = hashlib.new(algorithm), hashlib.sha256()
        with path.open("rb") as handle:
            while block := handle.read(1024*1024):
                source_hash.update(block); sha.update(block)
        if path.stat().st_size != expected_size or source_hash.hexdigest() != checksum:
            raise ValueError(f"Existing immutable raw file fails published size/checksum: {path}")
        return {"file":str(path.relative_to(ROOT)),"bytes":expected_size,"sha256":sha.hexdigest(),
                "source_checksum":expected_checksum,"url":url,"reused":True}
    if path.name in {"", ".", ".."} or expected_size > remaining:
        raise ValueError("Invalid filename or download exceeds remaining byte budget")
    stream = tempfile.NamedTemporaryFile(prefix=".download_",suffix=".partial",dir=path.parent,delete=False)
    partial = Path(stream.name)
    total, sha = 0, hashlib.sha256()
    algorithm, checksum = expected_checksum.split(":",1)
    external = hashlib.new(algorithm)
    try:
        with stream as handle, urllib.request.urlopen(url, timeout=30) as response:
            while block := response.read(1024*1024):
                total += len(block)
                if total > remaining or total > expected_size:
                    raise ValueError("Stream exceeds declared size or budget")
                handle.write(block); sha.update(block); external.update(block)
        if total != expected_size or external.hexdigest() != checksum:
            raise ValueError("Published size/checksum mismatch")
        # Hard link creation fails atomically if another process has created the target.
        path.hardlink_to(partial)
        partial.unlink()
    except Exception:
        if partial.exists():
            partial.unlink()
        raise
    return {"file": str(path.relative_to(ROOT)), "bytes":total, "sha256":sha.hexdigest(), "source_checksum":expected_checksum,"url":url}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record",type=int)
    parser.add_argument("--file",action="append",default=[],help="Exact filename returned by the record inventory; defaults to metadata only")
    parser.add_argument("--max-gb",type=float,default=100.)
    args=parser.parse_args()
    if args.record <= 0 or not 0 < args.max_gb <= 100:
        parser.error("Positive record ID and byte budget <=100 GB required")
    endpoint=f"https://zenodo.org/api/records/{args.record}"
    try:
        with urllib.request.urlopen(endpoint,timeout=20) as response:
            raw=response.read(20*1024*1024+1)
        if len(raw)>20*1024*1024:
            raise ValueError("Unexpectedly large record metadata")
        record=json.loads(raw)
        files={f["key"]:f for f in record["files"]}
        print(json.dumps({"record":args.record,"files":[{"name":key,"bytes":f["size"],"checksum":f["checksum"]} for key,f in files.items()]},indent=2))
        if not args.file:
            return
        dest=ROOT/"data/raw"/f"zenodo_{args.record}"
        dest.mkdir(exist_ok=True)
        existing=sum(p.stat().st_size for directory in (ROOT/"data/raw",ROOT/"data/processed") for p in directory.rglob("*") if p.is_file())
        remaining=int(args.max_gb*1e9)-existing
        downloaded=[]
        for name in args.file:
            if name not in files or Path(name).name!=name:
                raise ValueError(f"Filename absent from verified inventory or contains directory components: {name}")
            f=files[name]
            result=retrieve(f["links"]["self"],dest/name,f["size"],f["checksum"],remaining)
            if not result.get("reused",False):
                remaining-=result["bytes"]
            downloaded.append(result)
            manifest={"record":args.record,"retrieved_utc":datetime.now(timezone.utc).isoformat(),"files":downloaded}
            # Unique acquisition manifests preserve earlier runs.
            manifest_path=dest/("acquisition_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%f")+".json")
            manifest_path.write_text(json.dumps(manifest,indent=2)+"\n")
    except (OSError,ValueError,KeyError,urllib.error.URLError) as exc:
        parser.exit(2,f"Acquisition failed; no dataset success claimed: {exc}\n")


if __name__=="__main__":
    main()
