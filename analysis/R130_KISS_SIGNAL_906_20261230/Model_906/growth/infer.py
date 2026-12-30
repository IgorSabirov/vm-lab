"""Exact local law identification with tagged positions and colours only on meetings."""
from itertools import product, permutations
from math import prod, factorial
import dense as M

def domain(m):
    return bool(m&5),bool(m&10)

blocks=[[j for j in range(16) if domain(j)==k] for k in product([False,True],repeat=2)]

def observe(z):
    first=next(i for i,(_,a,b) in enumerate(z) if b==0)
    return tuple((a,b,m if a is not None and b is not None else None) for m,a,b in z[first:]+z[:first])

def expand(f,needed):
    rows=[sorted(set(b).intersection(needed)-set(f)) for b in blocks]
    images=[permutations(sorted(set(b)-set(f.values())),len(r)) for b,r in zip(blocks,rows)]
    for variant in product(*images):
        g=f.copy()
        for r,v in zip(rows,variant):g.update(zip(r,v))
        yield g

def solved_count(f):
    return prod(factorial(len(set(b)-set(f))) for b in blocks)

def solve(observations,s,history):
    observed=iter(observations)
    start=next(observed)
    assert all(m is not None or (a,b)==(None,None) for a,b,m in start)
    initial=[(m or 0,a,b)for a,b,m in start]
    paths=[({0:0},initial)]
    counts=[solved_count({0:0})]
    history.append([{0:0}])
    for obs in observed:
        new=[]
        for f,z in paths:
            pre=M.Q(M.I(z),1) if s==1 else z
            for g in expand(f,{m for m,_,_ in pre}):
                w=[(g[m],a,b) for m,a,b in pre]
                if s==-1:w=M.I(M.Q(w,-1))
                if observe(w)==obs:new.append((g,w))
        paths=new
        history.append([f if s>0 else {v:k for k,v in f.items()} for f,_ in paths])
        counts.append(sum(solved_count(p) for p,_ in paths))
        if counts[-1]==1:
            f=next(expand(paths[0][0],range(16)))
            if s<0:f={v:k for k,v in f.items()}
            return counts,[f[i] for i in range(16)]
    raise ValueError('observations insufficient')

histories={}

def verification(s):
    def stream():
        z=M.parse('0DFE')
        for _ in range(64):
            yield observe(z)
            z=M.step(z,s)[1]
    histories[s]=[]
    counts,table=solve(stream(),s,histories[s])
    expected=M.L([(m,None if not m&5 else 0,None if not m&10 else 0) for m in range(16)],1)
    assert table==[m for m,_,_ in expected]
    print(s,counts,table,flush=True)
    return dict(surviving_laws=counts,learned_L=table)

def intersection():
    out=[]
    for minus in histories[-1]:
        row=[]
        for plus in histories[1]:
            count=0
            for a,b in product(minus,plus):
                if any(k in b and b[k]!=v for k,v in a.items()):continue
                h={**a,**b}
                if len(set(h.values()))!=len(h):continue
                count+=solved_count(h)
            row.append(count)
        out.append(row)
    return out
