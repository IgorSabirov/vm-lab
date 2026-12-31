from five import *
from layers import polar,template,cKDTree
import csv
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
def read(n):
    with open(n) as f:return list(csv.DictReader(f))
@lru_cache(None)
def ref(t):
    w=np.load('inputs/L'+t+'.npz')
    a=w['x'][0]
    q,T=choose(candidates(a),m=3)
    I=np.argmin(np.linalg.norm(a[q],axis=1))
    return T[I],w['n'],len(a)
def check(item):
    series,line=item
    t,b,j=[line[k] for k in ('root','b','j')]
    p=Path('state',series,f'{t}_{b}_{j}.npz')
    target=set(map(int,line['pids'].split()))
    if not target:return []
    B,n,m=ref(t)
    with np.load(p) as w:
        y=w['x'][-1];f=w['F'];z=y[m:]
        R,d,_=fit(w['x'][0,:m],y[:m])
    a=largest(z);frames=[(y@R+d,m)]
    for g in f:
        H,h,_=reg(z,g,a)
        frames.append((g@H@R+h@R+d,0))
    pos=frames[-1][0]
    q,A=choose(candidates(pos),m=3)
    ix=np.isin(q,list(target)); q=q[ix]; A=A[ix]
    assert set(q)==target
    dist,s=cKDTree(pos).query(pos[q,None]+template@A)
    assert dist.max()<=.27 and all(len(set(v)|{i})==19 for i,v in zip(q,s))
    V=np.broadcast_to(B,A.shape)
    def mode(X):return align(V,X,1).astype(int)-align(V,X,-1).astype(int)
    original=mode(A)
    assert (original==1).sum()==int(line['same']) and (original==-1).sum()==int(line['opposite'])
    checks=[];errors=[];neighbors=[]
    for g,off in frames:
        x=g[q+off];dx=g[s+off]-x[:,None]
        T=polar(template.T@dx)
        expected=x[:,None]+template@T
        err=np.linalg.norm(expected-g[s+off],axis=2).max(axis=1)
        ok=(cKDTree(g).query(expected)[1]==s+off).all(axis=1)
        geom=(abs(x@n)<=.55)&(abs(T[:,2]@n)>=np.cos(np.deg2rad(12)))
        checks.append((err<=.27)&ok&geom&(original!=0)&(mode(T)==original))
        errors.append(err);neighbors.append(ok)
    Y=read(p.with_suffix('.csv'))
    inter=set.intersection(*(set(map(int,r['pids'].split())) for r in Y))
    out=[]
    for k,i in enumerate(q):
        seq=''.join(str(int(v[k])) for v in checks)
        out.append(dict(series=series,root=t,b=b,j=j,center=i,sites=ids(s[k]),sign=original[k],sequence=seq,
            maxerr=max(v[k] for v in errors),nearest=int(all(v[k] for v in neighbors)),fixed=int(seq=='1111111'),alsoY=int(i in inter)))
    return out
if __name__=='__main__':
    for series in sys.argv[1:]:
        rows=read('results/five_'+series+'.csv')
        assert len(rows)==dict(large=128,largeH=32,S1=96)[series]
        with ProcessPoolExecutor(2) as pool:
            a=[r for rs in pool.map(check,[(series,line) for line in rows])for r in rs]
        assert len(a)==sum(int(r['plane']) for r in rows)
        print(series,len(a),sum(r['fixed'] for r in a),flush=True)
        savecsv('results/fixed_'+series+'.csv',a)
