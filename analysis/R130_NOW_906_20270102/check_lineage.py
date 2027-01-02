"""Check the direct source and the pinned links without downloading branch heads."""
from pathlib import Path
import hashlib, json, re
sources=json.loads(Path('sources.json').read_text())
ancestors={p['id']:p for p in sources['parents']}
assert len(ancestors)==len(sources['parents'])==8
assert ancestors['horizon']['blob']==ancestors['balance']['blob']
assert ancestors['corrected']['commit']==ancestors['reference']['commit']
assert ancestors['hybrid']['commit']==ancestors['ports']['commit']==ancestors['kernel']['commit']
lineage=Path('LINEAGE.md').read_text()
for p in ancestors.values():
    assert all(re.fullmatch('[a-f0-9]{40}',p[key]) for key in ('commit','blob'))
    assert p['url']==f"https://github.com/{sources['repository']}/blob/{p['commit']}/{p['path']}"
    assert p['url'] in lineage
    if p['role']=='direct':
        b=Path(p['local']).read_bytes()
        assert hashlib.sha256(b).hexdigest()==p['sha256']
        assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==p['blob']
print("Lineage OK: 8 fixed references, direct C++ source verified by blob and SHA-256")
