"""Restore immutable processed inputs from the public release packs."""
import argparse, gzip, hashlib, json, os, shutil
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024), b""): h.update(block)
    return h.hexdigest()
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--text-matrices",action="store_true")
    args=parser.parse_args()
    for pack in sorted((ROOT/"data/inputs").glob("*/pack.json")):
        spec=json.loads(pack.read_text()); target=ROOT/spec["destination"]; target.mkdir(parents=True,exist_ok=True)
        for entry in spec["files"]:
            out=target/entry["name"]
            if out.exists():
                if sha(out)!=entry["sha256"]: raise ValueError("Existing input differs: "+str(out))
                print("Verified",out.relative_to(ROOT)); continue
            temporary=out.with_suffix(out.suffix+".restoring")
            try:
                with temporary.open("xb") as dest:
                    for name in entry["parts"]:
                        source=pack.parent/name
                        if sha(source)!=entry["packed_sha256"][name]: raise ValueError("Pack checksum differs: "+name)
                        with (gzip.open(source,"rb") if entry["encoding"]=="gzip" else source.open("rb")) as stream:
                            shutil.copyfileobj(stream,dest,1024*1024)
                if sha(temporary)!=entry["sha256"]: raise ValueError("Restored checksum differs: "+str(out))
                os.replace(temporary,out)
            finally:
                if temporary.exists(): temporary.unlink()
            print("Restored",out.relative_to(ROOT))
        if args.text_matrices:
            import numpy as np
            with np.load(target/"counts.npz") as counts:
                for key in ("A","D"):
                    out=target/(key+".tsv.gz")
                    if out.exists(): print("Existing text export",out.relative_to(ROOT)); continue
                    np.savetxt(out,counts[key],fmt="%d",delimiter="\t")
                    print("Exported",out.relative_to(ROOT))
if __name__=="__main__": main()
