"""Reassemble public input archives, check all input SHA-256 and the complete package inventory."""
from pathlib import Path
import csv
import hashlib
import os
import subprocess
import sys
import tempfile
here=Path(__file__).resolve().parent
root=here/'package'
def read(path):
    with (here/path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def require(condition, message):
    if not condition:
        raise ValueError(str(message))
def local(s):
    require(s and Path(s).name==s and s not in ['.','..'] and '\\' not in s,s)
    return s
def digest(data):
    return hashlib.sha256(data).hexdigest()
def restore():
    inputs=read('CHECKS.tsv')
    pieces=read('VOLUMES.tsv')
    require(len(inputs)==len({r['file'] for r in inputs})==66,'Expected 66 input archives')
    built=0
    for r in inputs:
        name=local(r['file'])
        target=root/'inputs'/name
        parts=[p for p in pieces if p['original']==name]
        if parts:
            data=bytearray()
            for p in parts:
                part=here/'volumes'/local(p['part'])
                block=part.read_bytes()
                require(len(data)==int(p['offset']) and len(block)==int(p['size']) and digest(block)==p['sha256'],part)
                data.extend(block)
            require(len(data)==int(r['size']) and digest(data)==r['sha256'],name)
            if not target.exists():
                with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as f:
                    f.write(data)
                tmp=Path(f.name)
                try:
                    os.link(tmp,target)
                finally:
                    tmp.unlink(missing_ok=True)
                built+=1
        require(target.is_file() and target.stat().st_size==int(r['size']) and digest(target.read_bytes())==r['sha256'],target)
    print('Verified',len(inputs),'archives,',len(pieces),'parts, reassembled',built,flush=True)
    subprocess.run([sys.executable,'-B','check_manifest.py','verify','.'],cwd=root,check=True)
if __name__=='__main__':
    restore()
