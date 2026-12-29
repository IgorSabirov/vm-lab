"""Check integrity and package links without re-running the scientific experiments."""
from pathlib import Path
import csv, hashlib, json, re, zipfile
from collections import Counter
if not __debug__: raise RuntimeError('Use Python without -O')
root=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
index={p:dig for dig,p in (l.split('  ',1) for l in (root/'SHA256SUMS').read_text().splitlines())}
for p,dig in index.items():
    assert sha(root/p)==dig, p
for p in root.rglob('*'):
    if p.is_file() and '__pycache__' not in p.parts and p.name!='SHA256SUMS':
        assert p.relative_to(root).as_posix() in index,p
sources=json.loads((root/'SOURCES.json').read_text())
for rel,digest in sources['public_sha256'].items():assert index[rel]==digest,rel
for name in ('Compass_906','Eight_906','Reveal_906'):
    sub=root/name
    src=(root/'Compass_906/prior' if name=='Reveal_906' else root)/(name+'.zip')
    with zipfile.ZipFile(src) as z:
        assert z.testzip() is None
        names=[f.filename for f in z.infolist() if not f.is_dir()]
        assert sorted(names)==sorted(k for k in index if k.startswith(name+'/'))
        for k in names:assert z.read(k)==(root/k).read_bytes(),k
    manifest=json.loads((sub/'SHA256SUMS.json').read_text())['files']
    assert len(names)==1+len(manifest)
    for k,v in manifest.items():
        f=sub/k
        assert v['size']==f.stat().st_size and v['sha256']==sha(f),k
    print(name,len(names),'unpacked files match ZIP')
for n in ('Compass_906','Eight_906'):
    data=(root/n/'engine/Hybrid_906.py').read_bytes()
    blob=hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
    assert blob==next(x['git_blob'] for x in sources['references'] if x['pr']==303)
for file in ('README.md','LINEAGE.md','Cubic_906/README.md'):
    path=root/file
    for link in re.findall(r'\]\(([^)]+)\)',path.read_text()):
        if not link.startswith('https://'):assert (path.parent/link.split('#')[0]).exists(),link
rows=list(csv.DictReader((root/'Cubic_906/events.csv').open()))
groups=Counter((x['law'],int(x['m']))for x in rows)
assert len(rows)==900 and len(groups)==20 and all(groups[l,m]==m**3 for l in ('G','joint','plus','minus') for m in range(1,6))
assert len(set(tuple(x[k] for k in ('law','m','i','j','k')) for x in rows))==900
for x in rows:
    if x['law']=='G': continue
    m,i,j,k,p,b,d=map(int,(x[k] for k in ('m','i','j','k','Tplus','Tminus','TD')))
    assert (p,b,d)==(2*m+2*i+1,5*m-2*i-j-k+1,p+4*m+j)
print('All',len(index),'SHA-256 hashes, links, #303 engine and 900 profiles verified.')
