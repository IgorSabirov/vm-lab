"""Full square tori, four-colour maps, and complete local symmetry tests."""
from pathlib import Path
import csv
from itertools import product, combinations, permutations
from collections import Counter
import json, sys

BASE=Path(__file__).resolve().parent
sys.path.insert(0, str(BASE.parent/'causal'))
from channels import step, cell, setcell, J, four, word, count_outside, mirror

assert __debug__
L=32
M=(16,16)
C=range(4)
OFFSETS=[(x,y) for x,y in product(range(-2,3),repeat=2) if (x,y)>(0,0)]
assert len(OFFSETS)==12


def backgrounds(n):
    # Each antipodal pair is present in one of two layer orientations.
    for support in combinations(OFFSETS,n):
        for signs in product((1,2),repeat=n):
            z=((0,)*L,)*2
            label=[]
            for (x,y),c in zip(support,signs):
                z=setcell(z,(M[0]+x,M[1]+y),c)
                z=setcell(z,(M[0]-x,M[1]-y),J[c])
                label.append((x,y,c))
            yield z,label


def rotate_swap(z):
    # Antipodal on a 32-torus: i -> -i mod 32.
    def revert(row):
        return (row&1) | (int(f'{row:032b}'[::-1],2) << 1 & 0xffffffff)
    return tuple(tuple(revert(plane[-j]) for j in range(L)) for plane in z[::-1])


def transposition(f):
    return f[0]=='0' and len(set(f))==4 and sum(str(i)!=v for i,v in enumerate(f))==2


def search():
    summary={}
    with (BASE/'maps.csv').open('w',newline='') as out:
        writer=csv.writer(out,lineterminator='\n')
        writer.writerow(['mode','pairs','support'] + [k+str(d*t) for d in (1,-1) for t in range(1,5) for k in ('map','outside')])
        for m,n in product((1,2), range(4)):
            hist={str(d*t):Counter() for d in (1,-1) for t in range(1,5)}
            types=Counter()
            examples={}
            count=0
            for z,label in backgrounds(n):
                count+=1
                assert rotate_swap(z)==z
                initial=four(z,M)
                maps={}
                row=[m,n,json.dumps(label,separators=(',',':'))]
                ends={}
                for d in (1,-1):
                    zs=initial
                    for t in range(1,5):
                        prev=zs
                        zs=tuple(step(q,L,m,d) for q in zs)
                        assert all(step(q,L,m,-d)==p for p,q in zip(prev,zs))
                        f=word(zs,M)
                        a=count_outside(zs,M)
                        maps[d*t]=f,a
                        hist[str(d*t)][f]+=1
                        row.extend((f,a))
                        if d<0:
                            assert (mirror(f),a)==maps[t]
                    ends[d]=zs
                assert all(ends[-1][i]==rotate_swap(ends[1][J[i]]) for i in C)
                writer.writerow(row)
                for t,(f,a) in maps.items():
                    if t>0 and transposition(f):
                        g,b=maps[-t]
                        if f!=g:
                            key=(t,f,g,a,b)
                            types[key]+=1
                            if key not in examples:
                                examples[key]=dict(label=label, maps=maps)
            res=[dict(t=k[0],forward=k[1],backward=k[2],outside=k[3:],number=v,witness=examples[k]) for k,v in sorted(types.items())]
            summary[f'm{m}_n{n}']=dict(count=count,all_maps=hist,distinct_mirrored_transpositions=res)
            print(m,n,count,types,flush=True)
    assert all(sum(summary[f'm{m}_n{n}']['count'] for n in range(4))==2049 for m in (1,2))
    return summary


def local():
    # Encode each quadruple of neighbours as a byte in little-endian base 4.
    quad=[tuple((k>>(2*i))&3 for i in C) for k in range(256)]
    pop=[tuple(sum((c>>s)&1 for c in w) for w in quad) for s in (0,1)]
    out={}
    for m in (1,2):
        fw, bw = bytearray(), bytearray()
        for a,b,c in product(range(256),range(256),C):
            p,x=c%2,c//2
            fp = int(not pop[0][b] and 1<=pop[0][a]<=m)
            fx = int(not pop[1][b] and 1<=pop[1][a]<=m)
            fw.append(x+2*(p^fx))
            bw.append((x^fp)+2*p)
        assert len(fw)==4**9
        tested={}
        for q in permutations(C):
            trans = [sum(q[w[i]]<<(2*i) for i in C) for w in quad]
            bad=rev=0
            i=0
            for a in trans:
                for b in trans:
                    k=(a*256+b)*4
                    for c in q:
                        value=q[fw[i]]
                        bad+=value!=fw[k+c]
                        rev+=value!=bw[k+c]
                        i+=1
            assert i==4**9
            tested[''.join(map(str,q))]=[bad,rev]
        out[str(m)]=dict(patterns_per_permutation=len(fw),
                         failures_commute_reverse=tested,
                         commute=[k for k,v in tested.items() if not v[0]],
                         reverse=[k for k,v in tested.items() if not v[1]])
        print('local',m,out[str(m)]['commute'],out[str(m)]['reverse'],flush=True)
    return out


if __name__=='__main__':
    result=dict(L=L,center=M,search=search(),pointwise=local())
    (BASE/'summary.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
