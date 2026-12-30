"""Exact independent check of obstructions. Uses integers, lists of port colours, no C++ code."""
from collections import Counter
from math import prod
from itertools import product,permutations
from pathlib import Path
import csv,sys
def decode(v):
    return (v&1)+((v&4)//2),((v&2)//2)+((v&8)//4)
def m(a,b):return (a&1)+2*(b&1)+2*(a&2)+4*(b&2)
def parse(w):return tuple(decode(int(x,16)) for x in w)
def support():
    perms=list(permutations([1,2,3]))
    for sa,sb,ca,cb in product(perms,repeat=4):
        if sa.index(2)!=ca.index(2) or sb.index(2)!=cb.index(2):continue
        yield ''.join(format(m((ca if b else sa)[a-1] if a else 0,(cb if a else sb)[b-1] if b else 0),'X')
                      for a,b in map(decode,range(16)))
def rot(w):return min(w[j:]+w[:j] for j in range(len(w)))
def orbit(w):return min(rot(w),rot(tuple((b,a)for a,b in reversed(w))))
def reshape(w):
    out=[]
    for j,(a,b) in enumerate(w):
        left=w[j-1];right=w[(j+1)%len(w)]
        if a==b==1:out.extend([(1,0),(0,1)])
        elif a==b==2:out.extend([(0,2),(2,0)])
        elif (a,b)==(1,0) and right==(0,1):out.append((1,1))
        elif (a,b)==(0,2) and right==(2,0):out.append((2,2))
        elif (a,b)==(0,1) and left==(1,0):continue
        elif (a,b)==(2,0) and left==(0,2):continue
        else:out.append((a,b))
    return tuple(out)
def tick(w,law,sign):
    if sign<0:
        u=tuple(law[c]for c in w)
        return reshape(tuple((u[i-1][0],b)for i,(a,b)in enumerate(u)))
    u=reshape(w)
    return tuple(law[(u[(i+1)%len(u)][0],b)]for i,(a,b)in enumerate(u))
def weight(w):return ''.join(str(sum((m(*p)>>i)&1 for p in w))for i in range(4))
def measure(items):return prod(c**c for c in Counter(items).values())
def profile(w):
    a,b=zip(*w)
    n=len(w)
    return n,measure(a)*measure(b),tuple(measure(zip(b,a[d:]+a[:d])) for d in range(n))
def check(code,n,s,x,y,t,load):
    law=dict(zip(map(decode,range(16)),parse(code)))
    if s<0:law={b:a for a,b in law.items()}
    u,v=x,y=parse(x),parse(y)
    assert orbit(x)!=orbit(y) and weight(x)==weight(y)==load and len(x)==len(y)==n
    for r in range(t):
        n,p,a=profile(u);m,q,b=profile(v)
        assert n==m and all(i*q==j*p for i,j in zip(a,b))
        u,v=tick(u,law,s),tick(v,law,s)
    assert rot(u)==rot(x) and rot(v)==rot(y)
if __name__=='__main__':
    assert __debug__
    out=Path(sys.argv[1])
    candidates=set(support())
    assert len(candidates)==144
    assert candidates=={r['outputs_0_to_F']for r in csv.DictReader(open('wide.csv'))}
    freq=Counter()
    for r in csv.DictReader((out/'cycles.csv').open()):
        code=r['law'];candidates.remove(code);freq[int(r['N'])]+=1
        check(code,int(r['N']),int(r['walk']),r['x'],r['y'],int(r['return']),'2222')
    print('Rejected:',freq,'Remaining:',candidates)
    assert candidates=={'048C15D92EA6FB73'}
    for sign in [-1,1]:
        for load,x,y in [('1122','00A458','0058A4'),('2211','00B205','007A01')]:
            check(next(iter(candidates)),6,sign,x,y,9,load)
    print('Two counterexamples at N=6 and both directions checked')
