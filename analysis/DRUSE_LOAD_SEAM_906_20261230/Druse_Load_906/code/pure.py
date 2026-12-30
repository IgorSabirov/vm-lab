"""Supplemental sensitivity tests and display frames of the same cloud 06."""
import sys
import load
from load import ROOT,np
import score
from pathlib import Path
def path(t):
    return ROOT/('cases' if t=='06_p_090' else 'alternative')/(t+'.npz')
tags=['06_p_000','06_p_h075','06_p_h090','06_p_075','06_p_090']
if __name__=='__main__':
    load.path=path
    if len(sys.argv)==1:print(*tags,sep='\n')
    elif sys.argv[1]=='summary':
        with np.load(ROOT/'starts'/'06.npz')as z:s=dict(z)
        g=score.structure(s['x'])
        rows=[score.row(path(t),s,g) for t in tags]
        score.write('pure',rows)
        print([(r['code'],r['n'],r['big'],r['mechanical'],r['orient'],r['end_orient']) for r in rows])
    else:
        t=sys.argv[1];assert t in tags
        load.probe_body(t,frames=t in tags[-2:])
