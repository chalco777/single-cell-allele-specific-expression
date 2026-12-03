"""Acquire the exact external reference resources, verifying historical SHA256."""
import hashlib,json,os,shutil,urllib.request
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1024*1024),b""):h.update(block)
    return h.hexdigest()
def main():
    folder=ROOT/"data/raw/resources";folder.mkdir(parents=True,exist_ok=True)
    for record in json.loads((ROOT/"data/reference_sources.json").read_text()):
        dest=folder/record["name"]
        if dest.exists():
            if dest.stat().st_size!=record["bytes"] or digest(dest)!=record["sha256"]:raise ValueError("Existing reference differs: "+str(dest))
            print("Verified",dest.name);continue
        temporary=dest.with_suffix(dest.suffix+".partial")
        try:
            with urllib.request.urlopen(record["url"],timeout=120) as src,temporary.open("xb") as out:shutil.copyfileobj(src,out)
            if temporary.stat().st_size!=record["bytes"] or digest(temporary)!=record["sha256"]:raise ValueError("Reference size/checksum differs: "+dest.name)
            os.replace(temporary,dest)
        finally:
            if temporary.exists():temporary.unlink()
        print("Downloaded and verified",dest.name)
if __name__=="__main__":main()
