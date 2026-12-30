"""Post-hoc numerical sensitivity check, repeat only the hits on the unique candidate."""
from pathlib import Path
import sys,csv
import numpy as np
from scipy.spatial import cKDTree
from measure import out,ROOT,save
target='2p010'
def path(t):return ROOT/'refine'/(t+'.npz')
def run(tag):
    from probe import probe
    assert tag in [target[:n] for n in range(2,6)]
    path(tag).parent.mkdir(exist_ok=True)
    np.savez(path(tag),**{mode+'_'+k:v for mode in ['half','quarter']for k,v in probe(tag,mode).items()})
def check():
    z=[]
    cand=[r['tag'] for r in csv.DictReader((out/'robust_paths.csv').open()) if all(r[s]=='+++'for s in ['S','S130','S140','same','survival_if_stable'])]
    assert cand==[target]
    for n in range(2,6):
        t=target[:n]
        with np.load(ROOT/'data'/t/'run.npz')as d, np.load(path(t))as q:
            x=d['x'];i,j=cKDTree(x).query_pairs(1.35,output_type='ndarray').T
            for m in ['main','half','quarter']:
                if m!='main':assert np.array_equal(q[m+'_dv'],d['dv'])
                b=d['bx'] if m=='main' else q[m+'_bx']
                good=np.linalg.norm(b[i]-b[j],axis=1)<=1.35
                z.append(dict(tag=t,g=n-1,mode=m,dt=.004 if m=='main' else float(q[m+'_dt']),
                    pairs=len(i),retained=int(sum(good)),S=good.mean()))
    save('refine',z)
    for m in ['main','half','quarter']:print(m,[round(r['S'],6) for r in z if r['mode']==m])
if __name__=='__main__':
    if len(sys.argv)>1:run(sys.argv[1])
    else:check()
