"""Cross-check using iid cylinder weight formula. Shares input words, avoids C++ seam algorithm."""
from functools import lru_cache
from fractions import Fraction
from itertools import product
from third import PAIR,LEFT,RIGHT,SPLIT,color,collide
import sys
law,s,src=sys.argv[1:]
s=int(s)
P,Q=(170,85) if s==1 else (85,170)
D=26
post=[color(a,law,1) if s<0 else a for a in range(256)]
gate=[int((a&48)==48) for a in range(256)]
pre={(a,i,j):color((a&15)|(collide(a>>4,s*(j-i))<<4),law,-1) if s>0 else (a&15)|(collide(a>>4,s*(j-i))<<4) for a in range(256) for i in range(2) for j in range(2)}
@lru_cache(None)
def edge(L,mask,g,inside,c,adj):
    fixed=P if L else Q
    free=255^fixed
    def cases():
        if mask==0:
            yield None,g,1
            return
        if mask<16:yield None,g,1
        for a in range(256):
            if gate[a]!=g:continue
            if (mask<16 and a!=mask) or (mask>=16 and bool(a&(mask&48))!=(mask&1)):continue
            for z in range(2):yield pre[a,z,inside] if L else pre[a,inside,z],z,(-1 if mask<16 else 1)
    ret=0
    for v,z,coeff in cases():
        for u in range(256):
            if u&fixed:continue
            f=1 if u&48 else 2*(1-z)
            if not f:continue
            x=(post[c|u],) if v is None else (post[(v&fixed)|u],post[c|(v&free)])
            e=x[0] in (LEFT if L else RIGHT)
            cost=len(x)+sum(t in SPLIT for t in x)
            y=x+(adj,) if L else (adj,)+x[::-1]
            cost-=sum(1 for ab in zip(y,y[1:]) if ab in PAIR)
            ret+=coeff*f*511**e*256**(5-cost-e)
    return ret
def weight(y,l,r):
    n=len(y)
    ret=0
    for a,b in product((0,1),repeat=2):
        gs=[a]+[gate[x] for x in y]+[b]
        v=[pre[x,gs[k],gs[k+2]] for k,x in enumerate(y)]
        inner=[post[(x&Q)|(z&P)] for x,z in zip(v,v[1:])]
        k=len(inner)+sum(w in SPLIT for w in inner)-sum(ab in PAIR for ab in zip(inner,inner[1:]))
        left=edge(True,l,a,gs[1],v[0]&P,inner[0] if inner[0] in LEFT else 0)
        right=edge(False,r,b,gs[-2],v[-1]&Q,inner[-1] if inner[-1] in RIGHT else 0)
        assert k<=D-10
        ret+=left*right*256**(D-10-k)
    return ret
if __name__=='__main__':
    acc=[0]*4
    for l in open(src):
        b,w,x,y,h=l.split()
        acc[int(b)]+=int(w)*weight(bytes.fromhex(h),int(x),int(y))
    print(law,s,*[str(Fraction(a,4*256**D)) for a in acc],flush=True)
