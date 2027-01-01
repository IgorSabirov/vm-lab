"""Tag T,G,N,V in every path before multiplying the moments. Direct partitions."""
from paths import *
from collections import Counter
def add(a,b):return tuple(i+j for i,j in zip(a,b))
R=7
null=(0,0,0,0)
T=dark[2];S=dark[4]
blocks=[(frozenset(a),frozenset(b))for k in (1,2,3) for a in combinations(T,k)for b in combinations(S,k)]
@cache
def distance(r):
    return 7-max(Counter(tuple(x-y for x,y in zip(q,p))for q,p in zip(r,r0)).values())
def build(w):
    layers=[{(w,r0,vac):{null:1}}]
    for p in range(1,R+1):
        nxt=defaultdict(lambda:defaultdict(int))
        for x,powers in layers[-1].items():
            for y,c,t in act(x):
                if distance(y[1])+sum(y[2])>R-p:continue
                j='TGN'.find(c)
                for e,v in powers.items():
                    k=list(e);k[j]+=1
                    nxt[y][tuple(k)]+=t*v
        layers.append(nxt)
    mom={q:defaultdict(int)for q in blocks}
    for p,L in enumerate(layers):
        for (w,r,u),coeff in L.items():
            for A,B in blocks:
                if not A<=w or B&w:continue
                dest=w^A^B,r,u
                for q in range(R-p+1):
                    if dest not in layers[q]:continue
                    s=comb(p+q,p)*(-1)**q*wt(dest)
                    for a,v in coeff.items():
                        for b,z in layers[q][dest].items():
                            mom[A,B][add(a,b)]+=s*v*z
    return {key:{e:scale(v,sum(e))for e,v in tab.items() if v} for key,tab in mom.items()}
def mult(a,b):
    z=defaultdict(int)
    for x,t in a.items():
        for y,v in b.items():
            if sum(x)+sum(y)<=R:z[add(x,y)]+=t*v
    return z
def mobius(m):
    raw=m[T,S]
    double=defaultdict(int);triple=defaultdict(int)
    for A,B in blocks:
        if len(A)!=1: continue
        for e,v in mult(m[A,B],m[T-A,S-B]).items():double[e]+=v
    for dst in permutations(S):
        prod={null:F(1)}
        for i,j in zip(sorted(T),dst):prod=mult(prod,m[frozenset({i}),frozenset({j})])
        for e,v in prod.items():triple[e]+=v
    return [(e,raw.get(e,0),double[e],triple[e],raw.get(e,0)-double[e]+2*triple[e])for e in sorted(set(raw)|set(double)|set(triple))]
sumups=[]
with (out/'six_site.csv').open() as f:
    ref=[a for a in csv.DictReader(f)if a['enabled']=='TG+-N'and a['observable']=='connected'and a['input']!='mix']
for z,w in zip(Z,dark):
    allterms=mobius(build(w))
    for k in range(8):
        val=sum(e[-1] for e in allterms if sum(e[0])==k)
        assert val*(-1)**((k+1)//2)==F(next(row['plus'] for row in ref if int(row['order'])==k and row['input']==z))
    for e,a,b,c,v in allterms:
        if not any([a,b,c]):continue
        k=sum(e);sgn=(-1)**((k+1)//2)
        sumups.append((z,k,'i' if k%2 else '1',*e,*[sgn*q for q in [a,b,c,v]]))
        if v:print(z,e,sgn*v)
write('tagged_kappa','input order unit T G N V raw pair_four three_pairs connected',sumups)
