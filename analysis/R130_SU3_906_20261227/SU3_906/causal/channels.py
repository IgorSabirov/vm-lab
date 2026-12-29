"""Post hoc tests on two archived Vlasov witnesses. Python 3.10+. Run without -O."""
import json
from itertools import product
from math import lcm
from pathlib import Path

assert __debug__
J = (0, 2, 1, 3)
C = range(4)
G19 = '0u0000000002v201202000000'
G24 = 'u01000v002200022'

def step(z, L, mode, d):
    """Full torus. Independent row-bit implementation of the two-layer law."""
    p, x = z[::d]
    mask = (1 << L) - 1
    def left(u):
        return ((u << 1) & mask) | (u >> (L-1))
    def right(u):
        return (u >> 1) | ((u & 1) << (L-1))
    y = []
    for j in range(L):
        a, b, c, e = x[j-1], x[(j+1)%L], left(x[j]), right(x[j])
        diag = left(a|b) | right(a|b)
        lo = a ^ b ^ c ^ e
        hi = (a & b) ^ (c & e) ^ ((a ^ b) & (c ^ e))
        fire = (lo & ~hi if mode == 1 else lo ^ hi) & ~diag
        y.append(p[j] ^ fire)
    return (x, tuple(y))[::d]

def cell(z, j):
    x,y = j
    return (z[0][y] >> x & 1) + 2*(z[1][y] >> x & 1)

def setcell(z, j, c):
    x,y = j
    b = list(map(list,z))
    for i in (0,1):
        b[i][y] = (b[i][y] & ~(1 << x)) | ((c >> i & 1) << x)
    return tuple(map(tuple,b))

def start(word, width, L, uv, d):
    z = ((0,)*L,)*2
    for i, c in enumerate(word.replace('u',uv[0]).replace('v',uv[1])):
        z = setcell(z,(i%width,i//width),int(c))
    return z[::d]

def four(z, M):
    return tuple(setcell(z,M,c) for c in C)

def count_outside(zs,M):
    return len({setcell(z,M,0) for z in zs})

def word(zs,M):
    return ''.join(str(cell(z,M)) for z in zs)

def evolve(z,n,L,m,d):
    for _ in range(n):
        z = step(z,L,m,d)
    return z

def record(found, zs, M, k):
    f = word(zs,M)
    if f[0]=='0' and len(set(f))==4 and f not in found:
        found[f] = [k,count_outside(zs,M)]

def mirror(f):
    return ''.join(str(J[int(f[J[i]])]) for i in C)

def check19(d):
    M,R,Q=(2,0),(1,0),(2,2)
    def advance(z,k): return evolve(z,k,5,2,d)
    # Test the archived correction criterion on all 4 x 4 trials.
    for u,v in product('12',repeat=2):
        x=advance(start(G19,5,5,u+v,d),6)
        assert (cell(x,M)==3)==(u==v)
        assert cell(advance(x,2)[::d],R)==2*(v=='1')
        for c,z in enumerate(four(x,M)):
            a=advance(z,1)
            b=advance(a,1)
            assert (cell(a[::d],R)&1) ^ (cell(b[::d],R)>>1) == (c!=3)
            assert (cell(b,R)==cell(advance(x,2),R)) == ((c==3)==(u==v))
    stem=start(G19,5,5,'22',d)
    assert advance(start('1002100200220201201000010',5,5,'00',d),46)==stem
    background=advance(stem,6)
    assert cell(background,M)==3
    orbits=[]
    for z in four(background,M):
        orbit=[]
        a=z
        while True:
            orbit.append(a)
            b=advance(a,1)
            assert step(b,5,2,-d)==a
            a=b
            if a==z: break
        orbits.append(orbit)
    periods=list(map(len,orbits))
    def state(k):
        return tuple(orbit[k%len(orbit)] for orbit in orbits)
    found={}
    for k in range(1,lcm(*periods)+1):
        record(found,state(k),M,k)
        if len(found)==6: break
    assert len(found)==6
    # Test both compositions of the first two transpositions involving the neutral type.
    switches = sorted((t, f) for f,(t,_) in found.items()
                      if f[3]!='3' and sum(int(f[c])!=c for c in C)==2)
    (t,f),(u,g) = switches
    compose = lambda a,b: ''.join(a[int(c)] for c in b)
    composed = [compose(g,f),compose(f,g)]
    actual = word(state(t+u),M)
    assert actual not in composed
    print_test = dict(delays=[t,u],composed=composed,actual=actual)
    # Earliest aligned starts free of type 3 and blank at all three sites.
    def clean(z):
        return not any(p&x for p,x in zip(*z)) and not any(cell(z,j) for j in (R,Q,M))
    allowed=[[clean(z) for z in orbit] for orbit in orbits]
    delay=next(t for t in range(1,lcm(*periods)+1) if all(test[-t%len(test)] for test in allowed))
    starts=state(-delay)
    assert all(clean(z) for z in starts)
    assert tuple(advance(z,delay) for z in starts)==four(background,M)
    # Overapproximation: each of the four orbits may even choose a different delay.
    db=[]
    for orbit in orbits:
        index={}
        for t,z in enumerate(orbit):
            index.setdefault(setcell(z,M,0),[]).append((t,cell(z,M)))
        db.append(index)
    possible=[]
    for ext in sorted(set.intersection(*(set(ix) for ix in db))):
        for f in product(*(ix[ext] for ix in db)):
            possible.append(dict(times=[i for i,_ in f],outputs=''.join(str(c) for _,c in f)))
    assert sorted(a['outputs'] for a in possible)==['0123','0213']
    def show(z):
        return ''.join(str(cell(z,(i%5,i//5))) for i in range(25))
    return dict(composition=print_test, periods=periods, common_period=lcm(*periods), first=found,
                earliest_blank_start=delay, seeds=[show(z) for z in starts],
                control=[show(z) for z in state(0)], exterior_equal_without_synchrony=possible)

def check24(d):
    M,R=(2,1),(2,3)
    def advance(z,k): return evolve(z,k,32,1,d)
    report={}
    for uv in ('11','12','21','22'):
        x=start(G24,4,32,uv,d)
        assert not any(p&y for p,y in zip(*x))
        for t in (3,5,6):
            z=advance(x,t)
            assert evolve(z,t,32,1,-d)==x
            zs=four(z,M)
            found={}
            for k in range(1,641):
                prev=zs
                zs=tuple(advance(y,1) for y in zs)
                if k==3 and t==3:
                    flip=[(cell(a[::d],R)&1) ^ (cell(b[::d],R)>>1) for a,b in zip(prev,zs)]
                    assert flip==[0,0,0,1]
                record(found,zs,M,k)
            assert all(evolve(a,640,32,1,-d)==b for a,b in zip(zs,four(z,M)))
            report[uv+'@'+str(t)]=dict(natural=cell(z,M),first=found)
    return report

def main():
    out={}
    for d in (1,-1):
        out[str(d)]=dict(Aim19=check19(d),Aim24=check24(d))
    for key in ['Aim19']+list(out['1']['Aim24']):
        def maps(d):
            report=out[str(d)]
            return (report[key] if key=='Aim19' else report['Aim24'][key])['first']
        assert {mirror(f):a for f,a in maps(1).items()}==maps(-1)
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=='__main__': main()
