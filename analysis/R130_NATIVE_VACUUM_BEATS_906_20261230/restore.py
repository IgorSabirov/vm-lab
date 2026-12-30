"""Restore missing outputs only. Never overwrite checked-in inputs."""
from pathlib import Path
import argparse, json, hashlib, zipfile
ROOT=Path(__file__).resolve().parent

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('archives',type=Path)
    inputs=ap.parse_args().archives
    specs=json.loads((ROOT/'recipe.json').read_text())['packages']
    missing={}
    for p,s in specs.items():
        file=inputs/(p+'.zip')
        body=file.read_bytes()
        if hashlib.sha256(body).hexdigest()!=s['sha256']:
            raise ValueError('Archive digest mismatch '+p)
        allowed=set(s['calculated'])|set(s['from_parent'])|{'REPORT.html'}
        with zipfile.ZipFile(file) as z:
            expected=[p+'/'+f for f,_ in s['zip_order']]
            if z.namelist()!=expected or len(set(expected))!=len(expected):
                raise ValueError('Unexpected archive layout')
            for k in expected:
                path=ROOT/k
                if path.is_symlink() or not path.resolve().is_relative_to(ROOT/p):
                    raise ValueError(k)
                data=z.read(k)
                if path.exists():
                    if path.read_bytes()!=data:
                        raise ValueError('Original input changed: '+k)
                elif k[len(p)+1:] in allowed:
                    missing[path]=data
                else:
                    raise ValueError('Missing original input: '+k)
        dest=ROOT/'archive'/file.name
        if dest.exists():
            if dest.read_bytes()!=body:
                raise ValueError('Different archive already present')
        else:
            missing[dest]=body
    for f,data in missing.items():
        f.parent.mkdir(exist_ok=True,parents=True)
        with f.open('xb') as dst:
            dst.write(data)
    print('Verified three archives. Restored files:', len(missing))

if __name__=='__main__':
    main()
