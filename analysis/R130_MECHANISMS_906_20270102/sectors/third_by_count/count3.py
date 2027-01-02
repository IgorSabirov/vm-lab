"""Third increment by upper occupancy. Lift LongG906's exact boundary enumerator
to sector coefficients. Each raw preimage contributes its actual upper port counts.
The lower row is either uniform (r=16) or completely empty (r=1)."""
from pathlib import Path
import sys, csv, io, contextlib
from collections import Counter
from functools import lru_cache
from math import comb
root=Path(__file__).parent.resolve()
sys.path.insert(0,str(root.parent.parent/'third'))
import boundary as b
orig=b.accumulate
def exps(raw):
    return sum(bool(u&5) for u in raw),sum(bool(u&10) for u in raw)
@lru_cache(None)
def endpoint(r,L):
    return Counter(exps([u]) for u in range(16*r) if (1<<u)&L)
@lru_cache(None)
def edges(r,L,R):
    h=Counter()
    for (i,j),c in endpoint(r,L).items():
        for (u,v),d in endpoint(r,R).items():h[i+u,j+v]+=c*d
    return h
def add(acc,w,raw,l,h):
    k=len(raw)
    d=k+(l!=b.ALL)+(h!=b.ALL)
    assert d<=11
    i,j=exps(raw)
    for r in ((16,1) if max(raw)<16 else (16,)):
        # d is the minimum ring size with no overlay. Coefficients in standard monomials.
        if l==h==b.ALL:
            base[r][d,i,j]+=w
        else:
            c=endpoint(r,l&h) if b.ALL in (l,h) else edges(r,l,h)
            for (a,e),v in c.items():base[r][d,i+a,j+e]+=w*v
        for n in range(2,d):
            if n>k:
                assert n==k+1 and l!=b.ALL and h!=b.ALL
                for (a,e),v in endpoint(r,l&h).items():
                    wrap[r][n,i+a,j+e]+=w*v
            elif raw[n:]==raw[:-n] and ((1<<raw[n-1])&l) and ((1<<raw[k%n])&h):
                a,e=exps(raw[:n])
                wrap[r][n,a,e]+=w
    return orig(acc,w,raw,l,h)
b.accumulate=add
def free(r,d):
    for i in range(d+1):
        for j in range(d+1):
            yield i,j,r**d*comb(d,i)*comb(d,j)*3**(i+j)
def advance(r,g):
    f=Counter()
    for (i,j),v in g.items():
        for u,w,c in free(r,1):f[i+u,j+w]+=v*c
    return f
tables={}
for law in 'GS':
    for s in (1,-1):
        base={r:Counter() for r in [16,1]}
        wrap={r:Counter() for r in [16,1]}
        with contextlib.redirect_stdout(io.StringIO()):
            total=b.exact(law,s)
        for r in (16,1):
            for n in range(2,12):
                g=Counter()
                for (d,i,j),w in base[r].items():
                    if d>n:continue
                    for a,k,v in free(r,n-d):
                        g[i+a,j+k]+=w*v
                for (m,i,j),w in wrap[r].items():
                    if m==n:g[i,j]+=w
                if r==16: assert sum(g.values())*256**(b.N-n)==total[n-2]
                tables[law,s,r,n]=g
        print(law,s,'done',flush=True)
for r in (16,1):
    for n in range(2,12):
        assert tables['S',1,r,n]==tables['S',-1,r,n]
        g=tables['G',-1,r,n].copy()
        g.subtract(tables['G',1,r,n])
        with (root/('N%d_r%d.csv'%(n,r))).open('w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['m/k',*range(n+1)])
            for i in range(n+1):w.writerow([i,*[g[i,j] for j in range(n+1)]])
        assert all(g[i,0]==g[0,i]==0 for i in range(n+1))
        negatives=[(i,j,g[i,j]) for i in range(1,n+1) for j in range(1,n+1) if g[i,j]<0]
        zeros=[(i,j) for i in range(1,n+1) for j in range(1,n+1) if not g[i,j]]
        print('r',r,'n',n,'total',sum(g.values()),'negative',negatives,'zero',zeros,'lift previous?',n>2 and advance(r,prev)==g,'symmetric?',all(g[j,i]==v for (i,j),v in list(g.items())),flush=True)
        prev=g
