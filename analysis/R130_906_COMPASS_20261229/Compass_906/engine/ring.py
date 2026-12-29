"""Exact named QI, and four square roots of the conditional bit flip.
The amplitudes have a power-of-two common denominator. Standard Python 3.10+.
Coordinates are clockwise and cyclic rotations are identified, unlike reflections.
"""
import csv, json, sys
from pathlib import Path
from itertools import product
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'inputs'))
import Hybrid_906 as ref   # used only for the classical cross-check
if not __debug__: raise RuntimeError('Run without -O')
ZERO, ONE = (0,0), (1,0)
def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c
def abs2(x): return x[0]**2+x[1]**2
def add(x,y): return x[0]+y[0],x[1]+y[1]
def canon(z):
    k = min(range(len(z)), key=lambda j:z[j][0])
    return z[k:]+z[:k]
def initial(word):
    return tuple((('atom',k),int(c,16)) for k,c in enumerate(word))
def split(t):
    return t[1:] if t[0]=='v' else (('l',t), ('r',t))
def glue(l,r):
    if l[0]=='l' and r==('r',l[1]): return l[1]
    return ('v',l,r)
def geom(z):
    # Determine the tiling on the input cycle. Emit one/two letters per tile.
    parts={3:(1,2),12:(8,4)}
    old={(1,2):3,(8,4):12}
    n=len(z)
    merged={k:old[m,z[(k+1)%n][1]] for k,(_,m) in enumerate(z)
            if (m,z[(k+1)%n][1]) in old}
    out=[]
    for k,(name,m) in enumerate(z):
        if (k-1)%n in merged: continue
        if k in merged: out.append((glue(name,z[(k+1)%n][0]),merged[k]))
        elif m in parts: out.extend(zip(split(name),parts[m]))
        else: out.append((name,m))
    return canon(tuple(out))
def move(z,rev):
    # In the inverse transport A is taken from the preceding site, B stays.
    out=[]
    for k,(name,m) in enumerate(z):
        v,q = z[(k+(-1 if rev else 1))%len(z)]
        ident = glue(split(v)[1],split(name)[0]) if rev else glue(split(name)[1],split(v)[0])
        out.append((ident,(m&10)+(q&5)))
    return canon(tuple(out))
def qi(z,rev=False):
    return geom(move(z,True)) if rev else move(geom(z),False)
def colors(m): return (m&1)+((m>>1)&2),((m>>1)&1)+((m>>2)&2)
def mask(a,b): return (0,1,4,5)[a]+(0,2,8,10)[b]
def classical(m,rev):
    a,b=colors(m)
    p=((0,3,1,2) if rev else (0,2,3,1)) if a*b else (0,2,1,3)
    return mask(p[a],p[b])
def refcheck():
    k=0
    for n in (1,2,3):
        for w in product(range(16),repeat=n):
            z=ref.named(w)
            for rev in (False,True):
                y=qi(z,rev)
                expected=(ref.backward if rev else ref.forward)(z,ref.EPS)
                assert y==canon(expected) and qi(y,not rev)==z
                k+=1
    for rev,m in product([False,True],range(16)):
        assert classical(m,rev)==ref.local(m,True,rev)
        assert classical(classical(m,rev),not rev)==m
    print('QI and inverses, exact named comparisons:',k,'| classical L:',32)

def pulse(c,s,j,rev):
    # Numerators only, common denominator 2; j=+1 or -1 conjugates the root.
    sw=(0,2,1,3)
    if rev: c=sw[c]
    choices = [(1,(2,0))] if c==1 else [
        (d,(s, s*j*(-1 if rev else 1)*(1 if c==d else -1))) for d in (2,3)]
    return choices if rev else [(sw[d],amp) for d,amp in choices]
@lru_cache(None)
def sites(m,s,j,rev):
    a,b=colors(m)
    if not a*b: return ((classical(m,rev),ONE),)
    return tuple((mask(c,d),mul(x,y)) for c,x in pulse(a,s,j,rev)
                 for d,y in pulse(b,s,j,rev))
def counts(z): return tuple(sum(bool(m&k) for _,m in z) for k in (5,10))
def get_transitions(z,s,j,rev,capacity):
    y=z if rev else qi(z)
    meetings=sum(bool(m&5) and bool(m&10) for _,m in y)
    v=[((),(4**(capacity-meetings),0))]
    for u,m in y:
        v=[(word+((u,n),),mul(a,b)) for word,a in v for n,b in sites(m,s,j,rev)]
    for w,c in v: yield (qi(w,True) if rev else w),c

def advance(psi,s,j,rev,measured,k):
    out=defaultdict(lambda:ZERO)
    for z,a in psi.items():
        for w,b in get_transitions(z,s,j,rev,k):
            out[w]=add(out[w],mul(a,(abs2(b),0) if measured else b))
    return {z:b for z,b in out.items() if b!=ZERO}

def solve(start,steps,rev,s,j,measured,raw=None):
    z0=initial(start)
    n=counts(z0)
    k=min(n)
    m=4**k
    psi={z0:ONE}
    sign=-1 if rev else 1
    out={}
    label='dephased' if measured else ('plus' if s==1 else 'minus')
    for t in range(steps+1):
        if t: psi=advance(psi,s,j,rev,measured,k)
        weights=defaultdict(int)
        for z,a in sorted(psi.items()):
            assert counts(z)==n and len(set(u for u,c in z))==len(z)
            p=a[0] if measured else abs2(a)
            weights[len(z)]+=p
            if raw is not None:
                raw.write(json.dumps([start,sign*t,label,z,*a,m**((2 if measured else 1)*t)],
                                     separators=(',',':'))+'\n')
        denom=m**(2*t)
        assert sum(weights.values())==denom
        out[sign*t]={q:F(v,denom) for q,v in sorted(weights.items())}
        if start=='6' and not rev and t in [1,2]:
            marg=[F(0) for _ in range(4)]
            for z,a in psi.items():
                assert len(z)==1 and z[0][0]==next(iter(psi))[0][0]
                marg[colors(z[0][1])[0]]+=F(a[0] if measured else abs2(a),denom)
            assert marg==([0,F(1,2),0,F(1,2)] if t==1 else [0,F(1,4),F(1,2),F(1,4)])
    if not measured:
        for _ in range(steps): psi=advance(psi,s,j,not rev,False,k)
        assert psi=={z0:(m**(2*steps),0)}
    return out
def run(base):
    refcheck()
    plan=json.loads((ROOT/'plan.json').read_text())
    table={}
    with (base/'states.jsonl').open('w') as raw,(base/'lengths.csv').open('w') as fo:
        wr=csv.writer(fo,lineterminator='\n')
        wr.writerow(['start','t','N','plus','minus','dephased','classical'])
        for st,steps in plan['selected'].items():
            for rev in [False,True]:
                cols=[]
                for s in (1,-1):
                    r=solve(st,steps,rev,s,1,False,raw)
                    assert r==solve(st,steps,rev,s,-1,False)
                    cols.append(r)
                cols.append(solve(st,steps,rev,1,1,True,raw))
                z=initial(st)
                for t in cols[0]:
                    if t:
                        change=lambda ring:tuple((u,classical(m,rev)) for u,m in ring)
                        z=qi(change(z),True) if rev else change(qi(z))
                    if rev and t==0: continue
                    for n in sorted({len(z)}.union(*(c[t] for c in cols))):
                        vals=[str(c[t].get(n,0)) for c in cols]
                        wr.writerow([st,t,n,*vals,int(len(z)==n)])
                        table[f'{st},{t},N={n}']=vals
    with (base/'comparison.csv').open('w') as fo:
        wr=csv.writer(fo,lineterminator='\n')
        wr.writerow(['claim','root','predicted','integer_check','abs_error','tolerance','status'])
        for key,expected in plan['targets'].items():
            assert table[key]==expected,(key,table[key],expected)
            for mode,e,a in zip(('plus','minus','dephased'),expected,table[key]):
                wr.writerow([key,mode,e,a,0,0,'pass'])
            print(key,table[key])
    for st in plan['selected']:
        for direction in [1,-1]:
            for i,j in [(0,2),(0,1)]:
                dif=[int(key.split(',')[1]) for key,vals in table.items()
                     if key.startswith(st+',') and direction*int(key.split(',')[1])>0 and vals[i]!=vals[j]]
                print(st,direction,'plus vs',('minus' if j==1 else 'dephased'),
                      'first length difference:',min(dif,key=abs) if dif else 'none within window')
if __name__=='__main__': run(Path(sys.argv[1]))
