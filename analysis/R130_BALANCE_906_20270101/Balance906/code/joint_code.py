"""Finite witness certificate for uniform cellwise factors of the two-row step."""
import sys
import json
from itertools import combinations, product
from pathlib import Path
from collections import Counter

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'inputs/Horizon/Horizon906/src'))
import rings as R
if not __debug__: raise RuntimeError("Enable assertions")

def p(z):
    return z&~((z&3)<<2)

def unpack(word):
    return tuple(x>>4 for x in word),tuple(x&15 for x in word)

def forward(z,c,s):
    g,w=R.step(unpack((z,*c)),s)
    return tuple(16*x+y for x,y in zip(g,w))

def trace(z,c,s,t):
    pair=unpack((z,*c))
    sizes=[]
    for _ in range(t):
        pair=R.step(pair,s)
        sizes.append(len(pair[0]))
    return tuple(sizes)

def distinguish(s):
    scheme=json.loads((HERE/'contexts.json').read_text())[str(s)]
    t=scheme["steps"]
    contexts=[tuple(int(x,16) for x in row) for row in scheme["contexts"]]
    codes={z:tuple(trace(z,c,s,t) for c in contexts) for z in range(256)}
    assert len(set(codes.values()))==144
    assert all((p(x)==p(y)) == (codes[x]==codes[y]) for x,y in combinations(range(256),2))
    sizes=[len(set(tuple(tape[:u] for tape in name) for name in codes.values())) for u in range(1,t+1)]
    return dict(experiments=len(contexts),steps=t,distinct_by_horizon=sizes,
        signatures_hex={f'{z:02X}':[''.join(f'{k:X}' for k in row) for row in name] for z,name in codes.items() if z==p(z)})

def propagation(s):
    pairs=[(x,y) for x,y in combinations(range(256),2) if p(x)==p(y)]
    elementary={q for q in pairs if (q[0]^q[1]).bit_count()==1}
    assert (len(pairs),len(elementary))==(160,128)
    # A finite set of contexts suffices for the implication graph.
    left=[0,1,2,3,0x33,0xFF,0x22,0x31,0x12,0x0F]
    right=[0,1,2,3,0x33,0xFF,0x11,0x32,0x21,0x0F]
    contexts=[(i,) for i in range(256)]+list(product(left,right))
    edges={q:set() for q in pairs}
    for x,y in pairs:
        for c in contexts:
            u=forward(x,c,s)
            v=forward(y,c,s)
            assert tuple(map(p,u))==tuple(map(p,v))
            changes=sum(a!=b for a,b in zip(u,v))
            for a,b in zip(u,v):
                # If only one slot differs, the multisets of labels force equality.
                # If the projected value is unique, a rotation must align that slot.
                if a!=b and (changes==1 or sum(p(k)==p(a) for k in u)==1):
                    edges[x,y].add(tuple(sorted((a,b))))
    hist=Counter()
    for q in pairs:
        seen={q}
        t=0
        while not elementary<=seen:
            new=seen.union(*(edges[v] for v in seen))
            assert len(new)>len(seen)
            seen=new
            t+=1
        hist[t]+=1
    # Closure of elementary identifications is exactly equality under p.
    for x,y in pairs:
        assert (x,y) in elementary or any(tuple(sorted((x,k))) in elementary and
            tuple(sorted((k,y))) in elementary for k in range(256))
    return dict(allowed_pairs=len(pairs),one_bit=len(elementary),total_arcs=sum(map(len,edges.values())),
                rounds_to_force_all_elementary=dict(sorted(hist.items())))
if __name__=='__main__':
    data={s:dict(test=distinguish(s),propagation=propagation(s)) for s in (1,-1)}
    print(json.dumps(data,indent=2))
