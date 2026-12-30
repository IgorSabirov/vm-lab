"""Verify every retained legacy input against the original Layers_906 inventory."""
from pathlib import Path
from check_manifest import fingerprint
import json
p=Path(__file__).resolve().parent/'ref'
f=json.loads((p/'original_manifest.json').read_text())['files']
n=0
for a in p.rglob('*'):
    if not a.is_file() or a==p/'original_manifest.json':continue
    assert fingerprint(a)==f[a.relative_to(p).as_posix()],a
    n+=1
print(n,'retained files verified against Layers_906')
