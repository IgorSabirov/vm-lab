from pathlib import Path
import sys, csv,itertools
import numpy as np
sys.path.insert(0,'vendor')
from scipy.spatial import cKDTree,ConvexHull
from scipy.spatial.transform import Rotation
from grains import _polar,_match,analyze
from relief import largest
tags=[str(k)+s for k in range(4) for s in 'mp']
alltags=tags+['h'+t for t in tags]+[p+s for p in ['z','hz','b'] for s in 'mp']
def get(path):
    with np.load(path) as d:return dict(d)
def save(name,data):
    with open('out/'+name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]))
        w.writeheader();w.writerows(data)
def rows(name):
    with open('out/'+name+'.csv') as f:return list(csv.DictReader(f))
def base(k):return Rotation.from_rotvec(np.array([1,2,3])*k*.21).as_matrix()
def rms(y):return np.mean(np.sum(y*y,axis=-1))**.5
def reg(x,y):
    a=x.mean(0);b=y.mean(0)
    R=_polar((x-a).T@(y-b))
    return R,b-a@R,rms((x-a)@R-(y-b))
def first(a,r=1):
    for j in range(len(a)-r+1):
        if all(a[j:j+r]):return j
def tm(j):return '' if j is None else round(.24*j,2)
def nums(a):return ' '.join(map(str,sorted(a)))
