from aliases import *
from itertools import product,permutations
from functools import lru_cache
from math import log2
import induct
induct.setlaw("G")
def enc(u,v):return ''.join(format(verify.m(a,b),'X')for a,b in zip(u,v))
def tagged(z):
 return tuple(''.join(str(c)for i,c in sorted((u[k+1],verify.decode(u[0])[k])for u in z if u[k+1]!=None))for k in (0,1))
def phi(w):return ''.join(str(b)for a,b in sorted(verify.parse(w)))
def names(a):return ''.join(str(i)+str(j)for i,j in a)
def simultaneous(z):return tuple(sorted((i,j)for m,i,j in z if i!=None and j!=None))
def tape(w,s,H,omax=10):
 z=dense.parse(w);out=[];period=0
 for t in range(H):
    y,v=dense.step(z,s)
    e=tuple((i,j)for i,j,x,b in marks(y,s));T=simultaneous(y)
    a,b=tagged(z);c,d=tagged(y)
    o=sig(v)if t<omax else None
    out.append(dict(E=e,T=T,ET=(e,T),M=len(e),N=len(v),O=o,word=cut(z),before=cut(y),colours=a+'/'+b,ec=tuple((i,j,c[i],d[j])for i,j in e)))
    z=v
    if not period and len(z)==len(w)and rot(tuple(z))==rot(tuple(dense.parse(w))):period=t+1
 return out,period
words=[''.join(m)for m in product('3679BCDEF',repeat=3)]
balanced=[w for w in words if weight(w)=='2222']
pool=[w for w in words if sig(dense.parse(w))==sig(dense.parse('7BC'))]
assert len(balanced)==len(pool)==36
assert balanced==pool
modes=['+','-','±']
def bits(w):return sorted(w)==list('7BC')
def obs(t,k):
    if k in t:return t[k]
    if k.startswith('P'):return tuple(int(tuple(map(int,k[1:]))in t[u]) for u in 'E')
    if k=='EO':return t['E'],t['O']
    if k=='ME':return t['M'],t['O']
    if k=='EN':return t['E'],t['N']
    if k=='ETN':return t['ET'],t['N']
    if k=='C':return tuple(sorted(a+b for i,j,a,b in t['ec']))
    raise KeyError(k)
def paths(records,w,k,mode,H):
    return tuple(tuple(obs(records[w,s][0][i],k)for s in ([1,-1]if mode=='±'else [1 if mode=='+'else -1]))for i in range(H))
def group(d,pool,k,m,H):
 a=defaultdict(list)
 for w in pool:a[paths(d,w,k,m,H)].append(w)
 return list(a.values())
def stats(g):
 return len(g),sum(len(u)==1 for u in g),sum(len(u)for u in g if len(set(map(phi,u)))==1),sum(len(u)for u in g if len(set(map(rot,u)))==1),sum(len(u)*log2(len(u)) for u in g)/sum(map(len,g)),max(map(len,g))
