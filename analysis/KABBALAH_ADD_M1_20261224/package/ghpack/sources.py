"""Rebuild source inventory, optionally comparing the private M1_Rhythm archive."""
from pathlib import Path
import csv, hashlib, json, sys,zipfile
def sha(b):
    return hashlib.sha256(b).hexdigest()
def sources(archive=None):
    a=Path(__file__).parent
    zipf=zipfile.ZipFile(archive) if archive else None
    def pr(n):
        return json.loads((a/f'metadata/pr{n}.json').read_text())['head_sha']
    data={}
    for n in [286,287]:
        folder='analysis/'+('M1_S64G_20261216' if n==286 else 'PROFUMO_DM_M1_20261216')
        for f in sorted((a/folder).rglob('*')):
            if not f.is_file():continue
            rel=f.relative_to(a).as_posix()
            b=f.read_bytes()
            data[rel]=dict(pr=n,source='https://github.com/IgorSabirov/vm-lab/blob/'+pr(n)+'/'+rel,sha256=sha(b),bytes=len(b))
        if zipf:
            if n==287:folder+='/bbn_m1'
            prefix=f'M1_Rhythm/inputs/{n}/'
            for m in zipf.namelist():
                if m.startswith(prefix) and not m.endswith('/'):
                    rel=folder+'/'+m[len(prefix):]
                    assert data[rel]['sha256']==sha(zipf.read(m))
                    data[rel]['M1_Rhythm_member']=m
    if zipf:zipf.close()
    print(json.dumps(dict(source_archive_sha256=sha(Path(archive).read_bytes()) if archive else None,files=data),indent=2))
if __name__=='__main__':sources(sys.argv[1] if len(sys.argv)>1 else None)
