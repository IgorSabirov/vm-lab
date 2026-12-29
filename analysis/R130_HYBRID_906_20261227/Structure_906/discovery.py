"""Extract common invariant pair relations and Boolean control/sensitivity factors.
The transition data contain no inferred target functions or carrier/colour matching.
"""
from itertools import permutations,product
from pathlib import Path
import json,csv
import Hybrid_906 as H
from trajectories import incidence
def load(n):return json.loads(Path(n+'.json').read_text())
def bools(n):return product((0,1),repeat=n)
def tables(samples):
    return {(d,x,y,a,b,u,v)for d,x,y,a,b,u,v,count in samples}
colors=range(3)
def omt():
    sols=[]
    for h in product((-1,0,1),repeat=9):
        if not any(h):continue
        if any(h[i*3+j]!=h[j*3+i] for i,j in product(colors,repeat=2)):continue
        if any({1,-1}<=set(h[3*i:3*i+3])for i in colors):continue
        for p in permutations(colors):
            if all(h[3*i+p[j]]==-h[3*j+p[i]]for i,j in product(colors,repeat=2)):
                sols.append((h,p))
    return sols
def idx(i,j):return (i-1)*3+(j-1)
def main():
    data=load('all')['transitions']
    t=tables(data)
    assert len(t)==72
    assert len({(d,x,y,a,b)for d,x,y,a,b,u,v in t})==72
    for f in ('B','three','witness'):
        assert tables(load(f)['transitions'])<=t
    # No prespecified observer: enumerate every nonconstant function of an
    # ordered pair invariant when both carriers see the same contact context.
    rels=[r for r in bools(9) if len(set(r))>1 and all(
        r[idx(a,b)]==r[idx(u,v)]for d,x,y,a,b,u,v in t if x==y)]
    assert len(rels)==2 and all(x!=y for x,y in zip(*rels))
    factors={}
    for d in (1,-1):
        sol=[]
        for gate in bools(4):
            for g in bools(3):
                for other in bools(3):
                    if all((rel[idx(a,b)]^rel[idx(u,v)])==gate[2*x+y]*g[a-1]*other[b-1]
                           for dd,x,y,a,b,u,v in t if dd==d for rel in rels):
                        assert g==other
                        sol.append((gate,g))
        assert len(sol)==1
        factors[d]=sol[0]
    # Compare to all O,M,T solutions. Bit weight is a separate restriction.
    hs=omt()
    hw=[(h,p)for h,p in hs if all((i+1).bit_count()==(p[i]+1).bit_count() for i in colors)]
    assert len(hs)==6 and len(hw)==2
    signatures=[(factors[-1][1][i],factors[1][1][i]) for i in colors]
    common=[i+1 for i,m in enumerate(signatures) if m==(1,1)]
    assert len(common)==1
    diag=[u-v for u,v in signatures]
    chosen=[(h,p) for h,p in hw if list(h[::4])==diag]
    assert len(chosen)==1
    h,p=chosen[0]
    active=lambda a,b:abs(h[3*(a-1)+p[b-1]])
    # Distinguish the target taken from OMT from the discovered common relation.
    signed={}
    for d in (1,-1):
        K=[]
        for cc in product((-1,0,1),repeat=3):
            if all(active(u,v)-active(a,b)==cc[a-1]*((v in common)-(b in common))+
                 cc[b-1]*((u in common)-(a in common)) for dd,x,y,a,b,u,v in t if dd==d):
                K.append(cc)
        assert len(K)==1
        signed[d]=K[0]
    log=list(csv.DictReader(open('46.csv')))
    edges={tuple(map(int,row['edge_AB']))for row in log if row['edge_AB']}
    maps=incidence(edges)
    matches={perm for perm in permutations((1,2,3))
       if any(all(tuple(int(i in pair)for pair in order)==signatures[perm[i]-1]
                  for i in colors)for order in permutations(edges))}
    assert maps==matches
    constant=[m for m in permutations((1,2,3)) if all(m==tuple(map(int,row['colors']))for row in log)]
    assert not constant
    full={}
    for start in ['all','three','B']:
        sample=load(start)['transitions']
        full[start]=dict(rows=len(sample),pair_steps=sum(row[-1]for row in sample),
                         changed_OMT=sum(n for d,x,y,a,b,u,v,n in sample if active(a,b)!=active(u,v)))
    return dict(nonconstant_common_relations=rels,gate_and_features=factors,
        sensitivity=signatures,common=common,omt=hs,weight_preserving=hw,
        selected_diagonal=diag,signed_coefficients=signed,
        matches=sorted(matches),constant_matches=constant,coverage=full)
if __name__=='__main__':
    print(json.dumps(main(),indent=1))
