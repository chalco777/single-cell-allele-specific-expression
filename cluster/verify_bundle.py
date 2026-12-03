"""Verify the extracted files against the snapshot manifest, without refitting."""
import hashlib,json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
manifest=json.loads((root/'cluster/transfer_manifest.json').read_text())
for entry in manifest['files']:
    path=root/entry['path'];digest=hashlib.sha256()
    assert path.stat().st_size==entry['bytes'],str(path)
    with path.open('rb') as handle:
        for block in iter(lambda:handle.read(8*1024*1024),b''):digest.update(block)
    assert digest.hexdigest()==entry['sha256'],str(path)
print('Verified',len(manifest['files']),'files; snapshot UTC:',manifest['created_utc'])
print(json.dumps(manifest['checkpoints'],indent=2))
