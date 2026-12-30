import numpy as np
import csv,json,os,sys,ctypes as ct,math
from pathlib import Path
from itertools import product
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
sys.path.insert(0,os.getcwd())
import engine as e
import coupling as c
OUT=Path('../../../results')
REF=Path('../../results')
CH=['D','Y','Li']
def write(name,rows):
    rows=list(rows)
    with (OUT/(name+'.csv')).open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def read(name,ref=False):return e.read((REF if ref else OUT)/(name+'.csv'))
def vec(vals,names=CH,pre=''):return {pre+k:z for k,z in zip(names,vals)}
def delta(a,b):return 1e6*np.log(a[:3]/b[:3])
def connect(name):
    lib=ct.CDLL('./'+name+'.so')
    assert lib.init()
    for f in ('setbirth','configure','profile'):
        getattr(lib,f).argtypes=getattr(e.net,f).argtypes
        getattr(lib,f).restype=getattr(e.net,f).restype
    lib.design.argtypes=[ct.c_int,ct.c_int]+[ct.c_double]*4;lib.design.restype=None
    lib.background.argtypes=[ct.c_void_p,ct.c_int];lib.background.restype=None
    return lib
libs={'A':connect('joint')}
def call(m=0,q=3200,tab='L',F=1.,lam=1.,r=1.,lo=0.,hi=0.,W=1.,scheme='A',Tonly=False,trace=False,omega=.02230,birth=None):
    if scheme=='R' and scheme not in libs:libs[scheme]=connect('rada')
    lib=libs[scheme];native=e.net;e.net=lib
    if trace:
        a=np.empty((8*q+2000,12));lib.background(a.ctypes.data,len(a))
    lib.design(-1 if Tonly else int(scheme=='R'),0,lo,hi,r,W)
    if birth is None:birth=c.begin if m&8 else 0.
    try:
        data=e.solve('A',w=omega,q=q,table=tab,F=F,lam=lam,law=c.series('A',1,m)[:2],birth=birth,details=True)[0]
        if trace:
            n=lib.usedrows();return data,a[:n].copy()
        return data
    finally:
        if trace:lib.background(None,0)
        e.net=native
def scenarios(q):
    m={}
    for r in read('match_runs',True):
        if r['word']!='A' or r['sign']!='1' or int(r['q'])!=q or r['table']!='L' or float(r['lam'])!=1.:continue
        if r['mode']=='raw':m[r['label']]=(int(r['mask']),1.)
        if r['mode']=='common' and r['label']=='H':m['H_equal']=(8,float(r['F']))
    for r in read('match_color',True):
        if r['word']=='A' and r['sign']=='1' and int(r['q'])==q and r['table']=='L' and r['mode']!='raw':
            m['VQMH_'+r['mode']]=(15,float(r['F']))
    return m
def vary(tab,key,h):
    # Physical perturbation distinct from refinement q and from the amplitude F.
    if key in ['ddHe3n','ddtp']:
        j=e.ids.index(key)
        if tab=='L':
            v=e.v.copy(); v[j]*=e.unc[j]**h
            return (e.interp(e.u,v),e.abc),1.,1.
        v=np.array(e.qv);v[j]*=np.loadtxt(e.root/e.files[j][1])[:,2]**h
        return (e.interp(e.g,v),e.abc2),1.,1.
    return tab,math.exp(h) if key=='photo' else 1.,math.exp(-h) if key=='tau' else 1.
