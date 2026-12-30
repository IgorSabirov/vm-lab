from pathlib import Path
import os, sys, csv, zipfile, subprocess, ctypes, tempfile, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np
os.chdir(Path(__file__).resolve().parent)
tmp=tempfile.TemporaryDirectory()
root=Path(tmp.name)
archive=Path('input/metronomes_moving_base.zip')
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='84aa6e3f6d34767c1d46ef594ceb3f5b3ae48a1eb3cc3f7d3f0d17e15c4a3c8e'
with zipfile.ZipFile(archive) as z:
    z.extractall(root)
sys.path.insert(0,str(root))
import experiment as e
subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','extra.cpp','-I'+str(root),'-o',str(root/'extra.so')],check=True)
check=ctypes.CDLL(str(root/'extra.so')).check
check.argtypes=e.run.__globals__['native'].argtypes
check.restype=None
def simulate(arg):
    h,mode,sigma,i=arg
    p=e.parameters(.5); y=e.initials[i]
    if mode=='passive': p[7]=0
    if mode=='free': p[2]=0
    seed=812700+i
    data=e.run(y,p,2400,sigma,seed,step=h)
    err=np.zeros(3)
    if mode=='active':check(y,p,h,round(.25/h),9600,sigma,seed,err)
    def score(x):
        s=e.stats(x[-1600:])
        # Passive control recorded by energy, never classified from vanishing signals.
        tag=e.branch(s) if mode!='passive' else 'passive'
        return [tag,*s,e.energy(x[-1],p)]
    out=[*arg, *err,*score(data)]
    for s in [0.,.012]: out+=score(e.run(data[-1],p,2400,s,915300+i,step=h))
    assert all(np.isfinite(v) for v in out if not isinstance(v,str))
    return out
labels=['branch','omega','omega1','omega2','lag','Rlag','mean_mag','min_mag','energy']
with open('measures.csv','w') as f,ThreadPoolExecutor(max_workers=2) as ex:
    w=csv.writer(f)
    w.writerow(['step','mode','sigma','id','backward_time','exit_index','local_error']+[k+'_'+v for k in ('first','clean','restored') for v in labels])
    for h in [.05,.025,.0125]:
        for mode in (['active','passive','free'] if h==.05 else ['active']):
            for s in [.012,.004,0.,.048]:
                rows=list(ex.map(simulate,[(h,mode,s,i) for i in range(96)]))
                w.writerows(rows);f.flush()
                from collections import Counter
                print(h,mode,s,*(Counter(row[x] for row in rows) for x in [7,16,25]),flush=True)
