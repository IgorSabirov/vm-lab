"""Exact spin coherence and cumulant from factorized words. Assumes paths.py."""
from paths import *
from collections import Counter
R=8
X=dark[2];Y=dark[4]
assert not X&Y and words(X)=='246' and words(Y)=='357'
def subsets(x):
    for k in range(1,len(x)+1):
        for a in combinations(sorted(x),k): yield frozenset(a)
blocks=[(a,b)for a in subsets(X)for b in subsets(Y) if len(a)==len(b)]
@cache
def distance(r):
    # Any unmoved sites have one common translation from the initial geometry.
    return 7-max(Counter(tuple(x-y for x,y in zip(q,p)) for q,p in zip(r,r0)).values())
def layers2(w,enabled):
    layers=[{(w,r0,vac):1}]
    for k in range(1,R+1):
        new=defaultdict(int)
        for x,a in layers[-1].items():
            for y,t,v in act(x):
                if t not in enabled:continue
                if sum(y[2])+distance(y[1])>R-k:continue
                new[y]+=a*v
        layers.append({x:a for x,a in new.items() if a})
    return layers
def compute(w,enabled):
    layers=layers2(w,enabled)
    result={ab:[0]*(R+1) for ab in blocks}
    for p,L in enumerate(layers):
        for x,a in L.items():
            u,r,f=x
            for I,J in blocks:
                if not I<=u or J&u:continue
                y=(u^I^J,r,f)
                for q in range(R+1-p):
                    b=layers[q].get(y,0)
                    if b:
                        result[I,J][p+q]+=(-1)**q*comb(p+q,p)*a*b*wt(x)
    return {key:[scale(c,k)for k,c in enumerate(seq)] for key,seq in result.items()}
def row(s,rel,x,k,bound):
    # All polynomials use (-it)^k, common phase removed for exact arithmetic.
    factor=(-1)**((k+1)//2)
    return (s,rel,k,'i' if k%2 else '1',factor*x,(-1)**k*factor*x,bound)
def multiply(a,b):
    return [sum((a[p]*b[k-p]for p in range(k+1)),F(0))for k in range(R+1)]
def connected(mom):
    z={}
    for I,J in blocks:
        y=mom[I,J].copy()
        for A,B in blocks:
            if A<I and B<J and min(I) in A:
                term=multiply(z[A,B],mom[I-A,J-B])
                y=[x-y for x,y in zip(y,term)]
        z[I,J]=y
    return z
results=[];small=[]
for enabled in ['TG+-N','T+-N','T','TG','G+-N']:
    print('calculating',enabled,flush=True)
    m=[compute(w,enabled)for w in dark]
    ps=[F(a,7) for a in [1,1,2,1,2]]
    assert [sum(x for x,w in zip(ps,dark) if j in w)for j in range(7)]==[F(3,7)]*7
    mix={q:[sum(p*a[q][j] for p,a in zip(ps,m)) for j in range(R+1)]for q in blocks}
    for label,M in zip(Z+['mix'],m+[mix]):
        C=connected(M)
        for k in range(R+1):
            for q in blocks:
                if enabled=='TG+-N':
                    small.append((label,words(q[0]),words(q[1]),k,M[q][k],C[q][k]))
            for what,a in [('raw',M),('connected',C)]:
                results.append(row(label,what,a[X,Y][k],k,enabled))
        if enabled=='TG+-N':
            print(label,M[X,Y],C[X,Y],flush=True)
        if label=='mix':
            assert all(not v for v in M[X,Y][1::2]+C[X,Y][1::2])
    if 'T' in enabled:
        assert m[2][X,Y][3]==-1 and m[4][X,Y][3]==1
        assert not any(connected(q)[X,Y][3] for q in m)
write('six_site','input observable order unit plus minus enabled',results)
write('blocks','input A B order raw_divided_by_minus_i_power connected_divided_by_minus_i_power',small)
