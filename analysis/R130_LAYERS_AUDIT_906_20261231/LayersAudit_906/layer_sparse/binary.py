from sparse import *
from itertools import product
labels=graph(10,1)
m=minimal(edges(labels))
cover=[sum(1<<j for j,r in enumerate(m) if (r>>t)&1) for t in range(72)]
@lru_cache(None)
def visit(need,k):
    if not need:return {0}
    if not k:return set()
    row=m[(need&-need).bit_length()-1]
    return {t|(1<<i) for i in bits(row) for t in visit(need&~cover[i],k-1)}
sol=sorted(visit((1<<len(m))-1,5))
assert not visit((1<<len(m))-1,4)
assert list(map(coords,sol))==[[27,29,48,59,60],[27,29,59,60,72]]
print(len(sol),list(map(coords,sol)),flush=True)
pairs=[(clean[x],clean[k]) for c in labels.values() for x,k in combinations(c,2)]
def check(lag):
    z={tuple(sorted((tuple(a[j-1] for j in lag),tuple(b[j-1] for j in lag)))) for a,b in pairs}
    obs=sorted({v for arr in z for a in arr for v in a if v!=0})
    choices=[]
    for j in range(len(lag)):
        must=set((a[j],b[j]) for a,b in z if sum(u!=v for u,v in zip(a,b))==1 and a[j]!=b[j])
        opts=[{v for i,v in enumerate(obs) if n>>i&1} for n in range(1,1<<len(obs))]
        choices.append([t for t in opts if all((x in t)!=(y in t) for x,y in must)])
    tested=0
    for f in product(*choices):
        tested+=1
        if all(any((u in g)!=(v in g) for u,v,g in zip(a,b,f)) for a,b in z):
            return f
    return dict(lags=lag,alphabet_nonzero=obs,feasible_predicate_counts_after_singletons=list(map(len,choices)),tested=tested,solved=False)
results=[]
for s in sol:
    r=check(coords(s))
    assert isinstance(r,dict)
    results.append(r)
six=[6,12,27,29,60,72]
assert all(any(bool(a[j-1])!=bool(b[j-1]) for j in six) for a,b in pairs)
(out/'binary.json').write_text(json.dumps(dict(minimum_integer_lags=5,all_optima=results,minimum_boolean_lags=6,nonzero_test=six),indent=2)+'\n')
