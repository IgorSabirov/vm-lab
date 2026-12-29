"""Offline integrity and cross-reference check, standard library, Python 3.10+."""
import hashlib, json, re, zipfile
from pathlib import Path
from crosscheck import main as check_algebra
root=Path(__file__).resolve().parent
assert __debug__, "run without -O"

def check_manifest(folder):
    names=set()
    for line in (folder/'SHA256SUMS').read_text(encoding='utf8').splitlines():
        digest,name=line.split('  ',1)
        assert name not in names
        names.add(name)
        assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==digest,name
    return names

def git_blob(f):
    b=f.read_bytes()
    return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()

names=check_manifest(root)
assert len(names)==62
print('Publication SHA-256 checks',len(names))
for folder,n in [('Uniqueness_906',15),('Structure_906',36)]:
    entries=check_manifest(root/folder)
    packaged={folder+'/'+k for k in entries|{'SHA256SUMS'}}
    with zipfile.ZipFile(root/(folder+'.zip'))as z:
        assert len(z.namelist())==len(packaged)==n
        assert set(z.namelist())==packaged=={k for k in names if k.startswith(folder+'/')}
        for k in packaged:
            assert z.read(k)==(root/k).read_bytes(),k
    assert (root/folder/'Hybrid_906.py').read_bytes()==(root/'Hybrid_906.py').read_bytes()
    print('Archive matches extracted tree',folder,n)
lineage=(root/'LINEAGE.md').read_text(encoding='utf8')
sources=json.loads((root/'SOURCES.json').read_bytes())['sources']
assert len(sources)==len(set(s['id'] for s in sources))==18
for s in sources:
    assert s['url'] in lineage
    assert s['url'].split('#')[0]==f"https://github.com/{s['repo']}/blob/{s['commit']}/{s['path']}"
    assert all(re.fullmatch('[0-9a-f]{40}',s[k])for k in ('commit','blob'))
    assert s['evidence'] in names
    if s['relation'] in ('identical_reference','identical_input'):
        assert git_blob(root/s['evidence'])==s['blob']
for name in names:
    if name.endswith('.md'):
        f=root/name
        for link in re.findall(r'\]\(([^)\s]+)\)',f.read_text(encoding='utf8')):
            if not link.startswith('https://'):
                assert (f.parent/link.split('#')[0]).exists(),(name,link)
assert check_algebra()==json.loads((root/'crosscheck.json').read_bytes())
print('Source records',len(sources),'local links and exact matrix checks OK')
