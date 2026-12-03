"""Snapshot all portable project advances, including raw data and complete checkpoints."""
import argparse, collections, datetime, hashlib, io, json, os, tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
SKIP={'.envs','.r-library','.r-library-cluster','.conda-pkgs','.mplconfig','.mplconfig-cluster',
      '.git','__pycache__','.pytest_cache','build','dist'}
class HashReader:
    def __init__(self,handle): self.handle=handle; self.digest=hashlib.sha256()
    def read(self,size=-1):
        data=self.handle.read(size); self.digest.update(data); return data

def portable_paths():
    for directory,dirs,names in os.walk(ROOT):
        dirs[:]=sorted(d for d in dirs if d not in SKIP)
        for name in sorted(names):
            yield Path(directory)/name

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='sc2_skyriver_full.tar.gz')
    args=parser.parse_args();dest=ROOT/args.output;entries=[];status={}
    # Exclusive creation avoids replacing an earlier snapshot.
    with tarfile.open(dest,'x:gz',compresslevel=1,dereference=True) as archive:
        for p in portable_paths():
            relative=p.relative_to(ROOT)
            if any(part in SKIP for part in relative.parts):continue
            if not p.is_file() or p.is_symlink():continue
            if len(relative.parts)==1 and p.name.endswith(('.tar.gz','.sha256')):continue
            if p.suffix in ('.pyc','.tmp','.so','.dylib','.o','.a'):continue
            if relative.as_posix()=='cluster/transfer_manifest.json':continue
            info=archive.gettarinfo(str(p),arcname=str(relative))
            if p.suffix=='.jsonl':
                lines=p.read_bytes().splitlines(keepends=True)
                data=b''.join(s for s in lines if s.endswith(b'\n'))
                rows=[json.loads(s) for s in data.splitlines()]
                keys=[r.get('gene_id',r.get('feature_id')) for r in rows]
                if keys and keys[0] is not None and len(keys)!=len(set(keys)):
                    raise ValueError(f'Duplicate checkpoint IDs: {p}')
                info.size=len(data);archive.addfile(info,io.BytesIO(data))
                digest=hashlib.sha256(data).hexdigest()
                if keys and keys[0] is not None:
                    status[str(relative)]=dict(rows=len(rows),statuses=dict(collections.Counter(r.get('status','') for r in rows)))
            else:
                # Hash exactly the streamed archive bytes, including files that may grow.
                with p.open('rb') as handle:
                    reader=HashReader(handle);archive.addfile(info,reader);digest=reader.digest.hexdigest()
            entries.append(dict(path=str(relative),bytes=info.size,sha256=digest))
        status['R_caches']={m:sum(e['path'].startswith(f'benchmarks/results/cuomo_day0_day3/all/{m}_feature_cache/') and e['path'].endswith('.rds') for e in entries) for m in ('airpart','daesc_bb','daesc_mix')}
        manifest=dict(created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),checkpoints=status,files=entries)
        data=(json.dumps(manifest,indent=2)+'\n').encode()
        info=tarfile.TarInfo('cluster/transfer_manifest.json');info.size=len(data);archive.addfile(info,io.BytesIO(data))
    (ROOT/'cluster/transfer_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    digest=hashlib.sha256()
    with dest.open('rb') as handle:
        for block in iter(lambda:handle.read(8*1024*1024),b''):digest.update(block)
    Path(str(dest)+'.sha256').write_text(digest.hexdigest()+'  '+dest.name+'\n')
    print(json.dumps(dict(archive=str(dest),bytes=dest.stat().st_size,checkpoints=status),indent=2))
if __name__=='__main__':main()
