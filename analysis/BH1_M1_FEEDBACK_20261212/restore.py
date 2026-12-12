"""Reconstruct the archived little-endian arrays as exact bytes in a fresh directory."""
from pathlib import Path
import hashlib
import json
import shutil
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
STAGES = ['BH1_Dyer','BH1_ports','BH1_M1','M1_NOW','M1_LOOP','M1_64']


def restore(dest):
    dest = Path(dest).resolve()
    if dest.is_relative_to(ROOT):
        raise ValueError('Choose an output directory outside this package')
    dest.mkdir(parents=True, exist_ok=False)
    for project in STAGES:
        shutil.copytree(ROOT / project, dest / project)
    source = json.loads((ROOT / 'numeric/map.json').read_text())
    for name,item in source.items():
        path = (dest / name).resolve()
        src = (ROOT / item['path']).resolve()
        if not path.is_relative_to(dest) or not src.is_relative_to(ROOT / 'numeric'):
            raise ValueError(name)
        x = np.loadtxt(src, delimiter=',', skiprows=1)
        if path.suffix=='.layers':
            assert x.ndim==2 and x.shape[1]==2
            x = x.T.ravel()
        elif path.suffix=='.incident':
            x = np.r_[item['step'], x]
        else:
            raise ValueError(name)
        buf = x.astype('<f8', copy=False).tobytes()
        if len(x)!=item['count'] or not np.isfinite(x).all() or hashlib.sha256(buf).hexdigest()!=item['sha256']:
            raise ValueError(name)
        with path.open('xb') as f:
            f.write(buf)
    print(f'{len(source)} float64 arrays restored and verified')


if __name__ == '__main__':
    if len(sys.argv)!=2:
        sys.exit('Usage: python3 -B restore.py NEW_DIRECTORY')
    restore(sys.argv[1])
