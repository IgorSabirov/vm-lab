import sys
sys.path.insert(0,'../contact')
from extract import extract,look
from pathlib import Path
import numpy as np
for p in sorted(Path('validation').glob('*_G1.npz')):
    v=extract(np.load(p)['x'])
    if v is None:print(p.stem,None);continue
    print(p.stem,len(v['ix']),[len(look(x)[5]) for x in v['x']],sum(np.linalg.norm(v['x'][0],axis=1)<=1.35))
    np.savez(p.with_name(p.name[:2]+'.npz'),**v)
