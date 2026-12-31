"""Launch from parent/contact, with that directory on PYTHONPATH."""
from pathlib import Path
import numpy as np, os, sys, time, hashlib
import experiment as ex
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from functools import lru_cache

HOME=Path(__file__).resolve().parent
OUT=Path(os.environ.get("S2OUT",HOME)).resolve()
os.environ["STATE"]=str(OUT/"state")
RADIUS={'S':2.65,'M':3.025,'L':3.4}
SETUPS=['CS','CM','CL','GS','GM']
BLOCKS=[(4,4),(2,4),(4,5),(4,6)]

def jobs():
    return [(root,b,j,h,setting) for h,b in BLOCKS for root,setting,j in product(ex.ROOTS,SETUPS,range(4))]
def label(t):
    root,b,j,h,s=t
    return f'{s}{h}/{root}_{b}_{j}'
def file(t):
    return OUT/'state'/(label(t)+'.npz')
def digest(*a):
    return hashlib.sha256(b''.join(x.tobytes() for x in a)).hexdigest()

@lru_cache(None)
def geom(root):
    with np.load('inputs/L'+root+'.npz') as w:
        ix,center,n,x=w['ix'],int(w['central']),w['n'],w['x']
    orig=ex.read(root)
    dist=np.linalg.norm(orig-orig[center],axis=1)
    assert np.array_equal(ix,np.flatnonzero(dist<3.4))
    return x,n,ix,center,dist[ix]

@lru_cache(None)
def bath(root,b,rin):
    rng=np.random.default_rng([3112907,ex.ROOTS.index(root),b])
    g,u=ex.gas(rng,rin=rin)
    return g,u,rng.normal(size=geom(root)[0][0].shape)

@lru_cache(40)
def quartet(root,b,s):
    x,n,ix,center,r=geom(root)
    rad=RADIUS[s[1]]
    rin=4.90 if s[0]=='C' else rad+1.50
    g,u,raw=bath(root,b,rin)
    sel=r<rad
    xs=np.ascontiguousarray(x[:,sel])
    m=sel.sum().item()
    es=np.array([ex.energy(np.vstack([z,g])) for z in xs])
    ts=.055+2*(es.mean()-es)/(3*m-3)
    assert ts.min()>0
    vs=[ex.temp(z,raw[sel],t) for z,t in zip(xs,ts)]
    return xs,vs,g,u,es,n,ix[sel],r[sel]<2.65,rin

def initial(root,b,j,s):
    x,v,g,u,_,n,_,_,_=quartet(root,b,s)
    return np.vstack([x[j],g]),np.vstack([v[j],u]),len(v[j]),n

def prepare():
    from larger import big_init
    info=[];rows=[]
    (OUT/'results').mkdir(exist_ok=True,parents=True)
    for root in ex.ROOTS:
        x,n,ix,c,r=geom(root)
        for key,R in RADIUS.items():
            y=x[:,r<R]
            info.append(dict(root=root,R=R,center=c,atoms=y.shape[1],core=int(sum(r<2.65)),nx=n[0],ny=n[1],nz=n[2],
               minD=min(cKDTree(z).query(z,2)[0][:,1].min() for z in y),D5=ex.ids([len(ex.look(z)[5]) for z in y]),G1_ids=ex.ids(ix[r<R])))
    for root,b,s in product(ex.ROOTS,[4,5,6],SETUPS):
        xs,vs,g,u,es,n,ix,core,rin=quartet(root,b,s)
        e=[]
        for j in range(4):
            q,v,m,_=initial(root,b,j,s)
            if s=='CL':
                a,w,_,_=big_init(root,b,j)
                assert np.array_equal(q,a) and np.array_equal(v,w)
            closest=cKDTree(g).query(q[:m])[0].min()
            E=es[j]+.5*(v*v).sum()
            assert closest>1.35 and np.isfinite(E)
            e.append(E)
            rows.append(dict(root=root,b=b,j=j,setting=s,m=m,R=RADIUS[s[1]],rin=rin,gap=rin-RADIUS[s[1]],
                       sep=closest,E0=E,PE=es[j],Kdon=.5*(vs[j]**2).sum(),gas=digest(g,u),init=digest(q,v)))
        assert np.ptp(e)<1.e-9
    for root,b in product(ex.ROOTS,[4,5,6]):
        assert len({a['gas'] for a in rows if a['root']==root and a['b']==b and a['setting'][0]=='C'})==1
    ex.savecsv(OUT/'results'/'geometry.csv',info)
    ex.savecsv(OUT/'results'/'input.csv',rows)
    print(len(rows),'initial conditions checked', min(a['sep'] for a in rows),max(a['sep'] for a in rows),flush=True)

def launch(t):
    root,b,j,h,s=t
    if file(t).is_file() and file(t).with_suffix('.csv').is_file():return 'cached'
    ex.init=lambda root,b,j: initial(root,b,j,s)
    rr,elapsed=ex.process((root,b,j,h/1000,s+str(h)))
    return elapsed
if __name__=='__main__':
    prepare()
    if 'prep' in sys.argv:sys.exit(0)
    stamp=time.time()
    with ProcessPoolExecutor(int(os.environ.get('WORKERS','8'))) as p:
        for i,(t,elapsed) in enumerate(zip(jobs(),p.map(launch,jobs())),1):
            print(i,label(t),elapsed,round(time.time()-stamp,2),flush=True)
