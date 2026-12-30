"""Evaluate both normalizations of the contact overlap on verified reversals."""
from backward import BASE,load,digest,csvout
from scipy.spatial import cKDTree
import numpy as np

def analyze(root):
    path=BASE/'reverse'/root
    inverse=load(path/'decoded.json')
    rows=[]
    for k in range(4):
        node=root+'0'*k
        with np.load(BASE/'data'/node/'run.npz') as f:
            x=f['x'];bx=f['bx']
            h=inverse['phases']['hit'+str(k)]
            # The backward decoder emits hashes, not coordinates. Use those
            # exact states from the forward archive after matching both ends.
            assert h[0]==digest((bx,f['bv']))
            assert h[-1]==digest((x,f['v']+f['dv']))
            assert inverse['bodies'][node]==digest((x,f['v']))
        e0=cKDTree(x).query_pairs(1.35)
        e1=cKDTree(bx).query_pairs(1.35)
        ne=len(e0&e1)
        rows.append(dict(node=node,G=k+1,atoms=len(x),pre=len(e0),post=len(e1),kept=ne,
            lost=len(e0-e1),gained=len(e1-e0),S_fwd=ne/len(e0),S_back=ne/len(e1),J=ne/len(e0|e1)))
    return rows

if __name__=='__main__':
    csvout(BASE/'reverse'/'edges.csv',analyze('0p')+analyze('0m'))
