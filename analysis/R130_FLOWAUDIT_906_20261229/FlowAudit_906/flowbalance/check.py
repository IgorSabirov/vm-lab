"""Run in this folder with Python 3 + SymPy + mpmath. No network or IO."""
from collections import Counter, defaultdict
import math
import sympy as sp
from mpmath import iv
import dense, law, support
import second as q
import interference as path

dense.law='G'


def orbit(word, sign, p, limit=100):
    """One closed G orbit including permanent labels of A,B, modulo rotation."""
    z0 = z = dense.parse(word)
    assert sum(a is not None for m,a,b in z) == p == sum(b is not None for m,a,b in z)
    counts = Counter()
    passage = Counter()
    marks = defaultdict(list)
    for j in range(1, limit+1):
        before, z = dense.step(z, sign)
        for (m,a,b),(n,an,bn) in zip(before, before[1:]+before[:1]):
            if a is not None and b is not None:
                marks[a,b].append(passage[a,b])
                if m != (12 if sign>0 else 3):
                    passage[a,b] += 1
            if m in (3,12):
                counts[m] += 1
            if (m,n) == (1,2):
                counts['12'] += 1
                if sign < 0:
                    passage[a,bn] += 1
            if (m,n) == (8,4):
                counts['84'] += 1
                if sign > 0:
                    passage[an,b] += 1
        if not any(z[t:]+z[:t] == z0 for t in range(len(z))):
            continue
        ell = []
        for pair, times in marks.items():
            ell.extend(b-a for a,b in zip(times,times[1:]+[times[0]+passage[pair]]))
        assert min(ell,default=0) >= 0
        row = [counts[3],counts[12],counts['12'],counts['84'],sum(passage.values()),
               ell.count(0),ell.count(1),sum(a>1 for a in ell)]
        assert row[0]+row[1] == row[2]+row[3]
        assert row[5] == row[1 if sign>0 else 0]
        assert row[6]+row[7] == row[4]-row[3 if sign>0 else 2]
        return j, row
    raise ValueError("no tagged return within cap")


def cycles():
    print("p=q sign seed period  3 C 12 84 E ell0 ell1 ell>1")
    for p, words, det in [(2,['66','CC','CD','0B7'],96),
                          (3,['37E','666','69F','6CF','01F8C'],-18)]:
        cols = [0,1,2,4] + ([7] if p==3 else [])
        for sign in (1,-1):
            rows = []
            for word in words:
                period,row = orbit(word,sign,p)
                print(p,sign,word,period,*row)
                rows.append([row[i] for i in cols])
            value = sp.Matrix(rows).det()
            print("minor",value)
            assert value == sign*det


def shell():
    """Structural bounds ignoring names and cancellations. No amplitude inference."""
    states = support.sectors()
    positive = [x for x in states if support.energy(x)>len(x)]
    assert (len(states), len(positive)) == (236,202)
    print("cyclic masks in shell",len(states),"C>0",len(positive))
    seed = (0,6,9)
    for rule in ['G','joint']:
        graph = {x:set(support.step(x,rule,5,True)) for x in states}
        rev = defaultdict(set)
        for x,ys in graph.items():
            for y in ys:
                rev[y].add(x)
        for sign,adj in [(1,graph),(-1,rev)]:
            visited = {seed}
            queue = [seed]
            for x in queue:
                for y in adj[x]:
                    if y not in visited:
                        queue.append(y)
                        visited.add(y)
            hist = Counter((len(x),support.energy(x)-len(x),5-support.energy(x)) for x in visited)
            print(rule,sign,len(visited),"(L,C,N)",sorted(hist.items()))
            assert min(c for l,c,n in hist)>=1
            if rule=='joint':
                assert len(visited)==94 and hist[4,1,0]==24
            else:
                assert len(visited)==9 and max(map(len,visited))==3
    print("capacity 4-site subset, bits",math.log2(24))


def waiting(x,sign):
    return sum(m==(3 if sign<0 else 12) for _,m in x)


def co(x):
    return sum(bool(m&5) and bool(m&10) for _,m in x)


def interval_terms(x,op,sign,cache):
    """Reuse paths of second.py. Replace numerical gate amplitudes by intervals."""
    if op=='N':
        yield x,cache[op,5-q.R(x)]
        return
    if op=='J':
        y = q.I(x)
        if abs(len(x)-len(y))!=1 or q.R(y)>5:
            yield x,1
            return
        n = 5-min(q.R(x),q.R(y))
        yield x,cache['c',n]
        yield y,cache['s',n]
        return
    for y,b in q.terms(x,op,sign,.5):
        # P weights are dyadic Gaussian numbers only. No floating trigonometry.
        yield y,iv.mpc(b.real,b.imag) if op=='P' else b


def propagate(sign,last,marks,kind='net',symbolic=False):
    """Register counts per selected tick. No intermediate readout/postselection."""
    q.r = law.Ring('906')
    if symbolic:
        v = {(q.r.start,()):sp.Integer(1)}
        zero = sp.Integer(0)
    else:
        iv.dps = 30
        v = {(q.r.start,()):iv.mpc(1)}
        zero = iv.mpc(0)
        cache = {('N',k):iv.exp(-sign*iv.j*k) for k in range(3)}
        for k in (1,2):
            cache['c',k] = iv.cos(iv.sqrt(k)/2)
            cache['s',k] = -sign*iv.j*iv.sin(iv.sqrt(k)/2)
    for j in range(1,last+1):
        for op in ('SPQIJN' if sign<0 else 'NJIQPS'):
            frontier = {}
            for (x,record),a in v.items():
                if j in marks and op==('I' if sign<0 else 'J'):
                    delta = co(x)-waiting(x,sign)
                    if kind=='free':
                        delta += waiting(q.I(x),sign)
                    record += (delta,)
                routes = path.ops(x,op,sign) if symbolic else interval_terms(x,op,sign,cache)
                for y,b in routes:
                    assert 1<=q.R(y)-len(y) and q.R(y)<=5
                    r = record
                    if j in marks and kind=='net' and op==('J' if sign<0 else 'I'):
                        r = r[:-1]+(r[-1]+waiting(y,sign),)
                        assert 0<=r[-1]<=2
                    frontier[y,r] = frontier.get((y,r),zero)+a*b
            v = frontier
    if symbolic:
        return path.reduce(sp.sympify(sum(a*sp.conjugate(a).subs(path.z,1/path.z)
                                          for (x,r),a in v.items() if len(x)==4)))
    def norm2(z):
        return z.real**2+z.imag**2
    total = sum(norm2(a) for a in v.values())
    assert 1 in total and float(total.delta)<1e-18
    return sum(norm2(a) for (x,r),a in v.items() if len(x)==4)


def record():
    print("Exact P4(-7)")
    for kind,marks in [('net',()),('free',(2,)),('net',tuple(range(1,8)))]:
        p=propagate(-1,7,marks,kind,True)
        print(kind,marks,p)
        expected = path.c1**4*path.c2**2/32 if kind=='free' else 0
        assert sp.expand(p-expected)==0
    for sign,tick in [(-1,4),(1,6)]:
        p = propagate(sign,12,())
        r = propagate(sign,12,(tick,))
        print("P4",sign*12,"baseline",p,"record at",sign*tick,r)
        print("difference",r-p)
        assert 0 not in (r-p)
        assert (r-p)*sign > 0

if __name__=='__main__':
    cycles()
    shell()
    record()
    print('OK')
