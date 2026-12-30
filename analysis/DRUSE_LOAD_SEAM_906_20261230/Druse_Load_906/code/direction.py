"""Exploratory checks on a fixed lower dose grid point and a fixed perpendicular."""
import sys
import load
import score
from load import ROOT,np
import repeat
from pathlib import Path
A=ROOT/'alternative'
def tags():
    return [f'{k:02d}_p_075'for k in range(24)]+['r'+t[:2]+t[3]+'_p_090' for t in repeat.survivors()]
def use_axis(tag):
    normal=np.array([1.,.2,.1]) if tag.endswith('075')else np.array([-.2,1.,0.])
    load.axis=score.axis=normal/np.linalg.norm(normal)
    load.path=lambda t:A/(t+'.npz')
def summarize():
    rows=[]
    for tag in tags():
        use_axis(tag)
        key=tag.split('_')[0]
        with np.load(ROOT/'starts'/(key+'.npz')) as z:s=dict(z)
        q=score.row(load.path(tag),s,score.structure(s['x']))
        rows.append(dict(direction='same' if tag.endswith('075')else 'perp',**q))
    score.write('alternative',rows)
    for k in ('same','perp'):
        z=[r for r in rows if r['direction']==k]
        print(k,len(z),{t:sum(r[t]for r in z) for t in ('intact','mechanical','split','druse_both')})
if __name__=='__main__':
    if len(sys.argv)==1:print('\n'.join(tags()))
    elif sys.argv[1]=='summary':summarize()
    else:
        t=sys.argv[1];use_axis(t);load.probe_body(t)
