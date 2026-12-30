"""Exact three-step identities for G=LQI. No external dependency."""
import sys
sys.dont_write_bytecode = True
from pathlib import Path
import csv
from itertools import product
from collections import Counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent / 'source'))
import dense as D
import Hybrid_906 as H
D.law='G'

def col(z):
    x = int(z,16)
    return ((x&1)+((x&4)>>1), ((x&2)>>1)+((x&8)>>2))
def mask(a,b):
    return format((0,1,4,5)[a]+(0,2,8,10)[b],'X')
def txt(z):
    return ''.join(format(m,'X') for m,_,_ in z)
def contacts(z):
    return ' '.join(f'A{a}B{b}' for m,a,b in z if m==15)
def eq(z,y):
    return len(z)==len(y) and any(z[k:]+z[:k]==y for k in range(len(y)))
def named(w):
    return H.named(tuple(int(i,16) for i in w))
def one(out):
    summary=[]
    for c in '3679BCDEF':
        w='09'+c+'6'
        a,b=col(c)
        u0=named(w)
        for sign,op in ((1,H.step),(-1,H.undo)):
            z=D.parse(w)
            u=u0
            for t in range(7):
                same=H.equal(u,u0)
                assert H.cyclic(H.word(u))==H.cyclic(tuple(s for s,i,j in z))
                summary.append([w,sign,t,txt(z),contacts(z),int(eq(z,D.parse(w))),int(same)])
                if c not in '3C':
                    assert (eq(z,D.parse(w)))==(t%3==0)
                    assert same==(t%6==0)
                    if t<3 and sign==1:
                        pairs=({(1,1):a==3 and b==3},
                               {(1,0):a==2,(2,1):b==2},
                               {(0,1):b==1,(1,2):a==1})[t]
                        assert {(i,j) for s,i,j in z if s==15}=={k for k,v in pairs.items() if v}
                elif t==3:
                    assert H.cyclic(H.word(u))!=H.cyclic(H.word(u0))
                u=op(u)
                z=D.step(z,sign)[1]
    with (out/'pairs.csv').open('w') as f:
        t=csv.writer(f,lineterminator='\n')
        t.writerow(['start','sign','elapsed','masks','F_pairs','tagged_return','named_return'])
        t.writerows(summary)
def pack(v):
    return D.parse(''.join('09'+s+'6' for s in v))
def at(u,s):
    a,b=zip(*(col(c) for c in u))
    n=len(u)
    y=pack([mask(a[(i+s)%n],b[i]) for i in range(n)])
    return [(m,(i+3*s)%(3*n) if i is not None else None,j) for m,i,j in y]
def bad(z):
    return any(s in (3,12) for s,i,j in z)
def blocks(out):
    rows=[]
    for n in range(1,5):
        counts=Counter()
        for v in product('679BDEF',repeat=n):
            y=pack(v)
            a,b=map(set,zip(*(col(c) for c in v)))
            keep=not (a & b & {1,2})
            assert not bad(y)
            for j in range(1,n+1):
                for k in range(3):
                    y=D.step(y,1)[1]
                    assert len(y)==n*(4,3,4)[k]
                assert y==at(v,j)
                if bad(y):
                    assert not keep
                    assert len(D.step(y,1)[1])>4*n
                    counts['exit'+str(j)]+=1
                    break
            if keep:
                assert y==pack(v)
                counts['stable']+=1
                for j in range(1,n+1):
                    for k in range(3):y=D.step(y,-1)[1]
                    assert eq(y,at(v,-j))
        assert sum(counts.values())==7**n
        rows.append([n,7**n,counts['stable']]+[counts['exit'+str(j)] for j in range(1,4)])
    with (out/'blocks.csv').open('w') as f:
        t=csv.writer(f,lineterminator='\n')
        t.writerow(['blocks','all','stable','exit1','exit2','exit3'])
        t.writerows(rows)
    print(rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    out=Path(sys.argv[1]) if len(sys.argv)>1 else HERE
    out.mkdir(exist_ok=True,parents=True)
    one(out)
    blocks(out)
