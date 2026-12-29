"""Structural reachability for all masks without names and for complete additive energy certificate.
No oscillator amplitudes are inferred from these upper bounds."""
from itertools import product,combinations
from functools import lru_cache
from collections import Counter,defaultdict,deque
from pathlib import Path
import sys,csv,math
import sympy as sp
def rec(name,rows):
    with (dest/(name+'.csv')).open('w')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def raw(x):return ''.join('%X'%v for v in x)
def canon(x):return min(x[j:]+x[:j]for j in range(len(x)))
def bits(v):return ((v&1)+((v&4)>>1),((v&2)>>1)+((v&8)>>2))
def mask(a,b):return ((a&1)+2*(a&2))+2*((b&1)+2*(b&2))
@lru_cache(None)
def I(z):
    # Every disjoint local rewrite is recognised on the input cycle.
    m=len(z);out=[]
    for j,v in enumerate(z):
        if (z[j-1],v)in ((1,2),(8,4)):continue
        if (v,z[(j+1)%m])in ((1,2),(8,4)):out.append(v+z[(j+1)%m])
        elif v==3:out.extend((1,2))
        elif v==12:out.extend((8,4))
        else:out.append(v)
    return canon(tuple(out))
def Q(z):return canon(tuple((u&10)|(v&5)for u,v in zip(z,z[1:]+z[:1])))
def S(z):return canon(tuple(((x>>2)+((x&3)<<2))for x in z))
def P(z,law):
    if law in ('A','C2','S'):return [z]
    opts=[]
    for v in z:
        a,b=bits(v)
        c=mask((0,1,3,2)[a],(0,1,3,2)[b])if a and b else v
        opts.append([c] if c==v or law=='G' else [c,v])
    return [canon(tuple(r))for r in product(*opts)]
def energy(z):return len(z)+sum((x//4).bit_count()for x in z)
def step(z,law,E=-1,contact=False):
    w=I(z);assert I(w)==canon(z)
    if E>=0 and energy(w)>E:w=z
    for x in ({w,z}if contact and abs(len(z)-len(w))==1 else {w}):
        for y in P(Q(x),law):
            u=y if law in ('A','C2')else S(y)
            if E>=0 and energy(u)>E:u=y
            yield u
def sectors():
    states=set()
    for n in range(2,6):
        for a in combinations(range(n),2):
            for b in combinations(range(n),2):
                for c,d,e,f in product((1,2,3),repeat=4):
                    x=[0]*n
                    for j,u in zip(a,(c,d)):x[j]+=mask(u,0)
                    for j,u in zip(b,(e,f)):x[j]+=mask(0,u)
                    if energy(x)<=5:states.add(canon(tuple(x)))
    return sorted(states,key=lambda t:(len(t),t))
def measure(states):
    rows=[];hits=[];certificate=[]
    seeds=[z for z in states if len(z)==3 and energy(z)==5]
    assert len(seeds)==72
    for law in ('C2','S','G','joint'):
        for c in [False,True]:
            plus={x:sorted(set(step(x,law,5,c)))for x in states};minus={x:[] for x in states}
            for x in states:
                for y in plus[x]:
                    minus[y].append(x)
                    certificate.append(dict(law=law,contact=int(c),src=raw(x),dst=raw(y)))
            for s,edge in [(1,plus),(-1,minus)]:
                def reach(z):
                    q=deque([z]);d={z:0}
                    while q:
                        x=q.popleft()
                        for y in edge[x]:
                            if y not in d:q.append(y);d[y]=d[x]+1
                    return d
                for seed in seeds:
                    tree=reach(seed)
                    depths=[min((j for x,j in tree.items()if len(x)==k),default=-1)for k in range(2,6)]
                    rows.append(dict(law=law,contact=int(c),s=s,seed=raw(seed),size=len(tree),Lmin=min(map(len,tree)),Lmax=max(map(len,tree)),**{'first'+str(i):v for i,v in enumerate(depths,2)}))
                    if seed==(0,6,9):
                        for x,j in tree.items():hits.append(dict(law=law,contact=int(c),s=s,mask=raw(x),depth=j,L=len(x),C=energy(x)-len(x),N=5-energy(x)))
    rec('reachable',rows);rec('906_support',hits);rec('edges',certificate)
    for law in ('C2','S','G','joint'):
        for c in [0,1]:
            f=[x for x in rows if x['law']==law and x['contact']==c and x['s']==1]
            print(law,c,Counter(x['Lmax']for x in f),[r for r in f if r['seed']=='069'])
def diagonal():
    logs=[];cert=[]
    for law in ('A','C2','S','G','joint'):
        m=4 if law=='A'else 16
        out=[]
        for v in range(m):
            a,b=bits(v)
            if law=='C2':u=[int(a==i)for i in (1,2,3)]+[int(b==i)for i in (1,2,3)]
            elif law=='S':u=[int(a in(1,2)),int(a==3),int(b in(1,2)),int(b==3)]
            else:u=[int(a>0),int(b>0)]
            out.append(u)
        V=sp.Matrix(out);assert V.rank()==len(out[0])
        mat=[]
        for n in range(1,4):
            for x in product(range(m),repeat=n):
                if x!=canon(x):continue
                for y in step(x,law):
                    d=[y.count(j)-x.count(j)for j in range(m)]
                    if not any(d):continue
                    assert all(sum(a*b for a,b in zip(d,v))==0 for v in zip(*out))
                    if len(mat)==m-len(out[0]):continue
                    if sp.Matrix(mat+[d]).rank()>len(mat):
                        mat.append(d);cert.append(dict(law=law,src=raw(x),dst=raw(y),diff=' '.join(map(str,d))))
        R=sp.Matrix(mat);piv=R.rref()[1];det=R[:,list(piv)].det()
        assert len(mat)+V.rank()==m and det!=0
        logs.append(dict(law=law,rank=R.rank(),width=m,generators=V.rank(),epszero=int(any(out[0])),minor=str(det),columns=' '.join(map(str,piv))))
    rec('invariants',logs);rec('rank_certificate',cert);print(logs)
if __name__=='__main__':
    dest=Path(sys.argv[1]);ss=sectors();print(len(ss));measure(ss);diagonal()
