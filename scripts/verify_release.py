"""Verify the immutable release inventory with standard-library SHA256."""
import hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    spec=json.loads((ROOT/"data/RELEASE_MANIFEST.json").read_text())
    failures=[]
    for entry in spec["files"]:
        path=ROOT/entry["path"]
        if not path.is_file(): failures.append(entry["path"]+": missing"); continue
        h=hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda:stream.read(1024*1024),b""): h.update(block)
        if path.stat().st_size!=entry["bytes"] or h.hexdigest()!=entry["sha256"]:
            failures.append(entry["path"]+": size/hash mismatch")
    if failures: raise SystemExit("\n".join(failures))
    print("Verified",len(spec["files"]),"release files and",spec["total_bytes"],"bytes.")
if __name__=="__main__": main()
