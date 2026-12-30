"""Двусторонний аффинный сертификат G для двух раскрасок одного кольца.
Один B, пять A. Все координаты относительно B в направлении, обратном движению A.
Срез непосредственно перед I при каждом направлении времени. Только Python 3.
"""
from dataclasses import dataclass
from typing import NamedTuple
import csv
from pathlib import Path

U, V = '491550', '495550'
S = (0, 2, 1, 3)
C = {1: (0, 2, 3, 1), -1: (0, 3, 1, 2)}


@dataclass(frozen=True, eq=False)
class F:
    """a+b*k, каждое сравнение доказывается для всех целых k >= 0."""
    a: int
    b: int = 0
    def __add__(self, y):
        return F(self.a+y.a, self.b+y.b) if isinstance(y,F) else F(self.a+y,self.b)
    __radd__ = __add__
    def __neg__(self): return F(-self.a,-self.b)
    def __sub__(self,y): return self+-y
    def __lt__(self,y):
        z=self-y
        assert (z.a<0 and z.b<=0) or (z.a>=0 and z.b>=0), (self,y)
        return z.a<0
    def __eq__(self,y):
        z=self-y
        assert (z.a==0 and z.b==0) or (z.a!=0 and z.a*z.b>=0), (self,y)
        return z.a==0
    def __mod__(self,d):
        assert not self.b%d
        return self.a%d
    def __str__(self): return str(self.a)+(f'{self.b:+}k' if self.b else '')


class State(NamedTuple):
    n: F
    x: tuple
    c: tuple


def recolour(c, i, s):
    return tuple((C[s] if j==i or (i is not None and j==5) else S)[u]
                 for j,u in enumerate(c))


def start(w,s):
    m=[int(q,16) for q in w]
    a=[j for j,u in enumerate(m) if u&5]
    b,=[j for j,u in enumerate(m) if u&10]
    c=tuple((m[j]&1)+((m[j]>>1)&2) for j in a)+(((m[b]>>1)&1)+((m[b]>>2)&2),)
    assert len(a)==5
    if s==-1:
        c=recolour(c,a.index(b) if b in a else None,-1)
    return State(F(len(w)),tuple(F((s*(j+(s==-1)-b))%len(w)) for j in a),c)


def tick(z,s):
    n,x,c=z
    for j,a in enumerate(x):
        assert not a<0 and a<n and a not in x[:j]
    def ix(t): return x.index(t) if t in x else None
    i,j,l=ix(0),ix(1),ix(n-1)
    if i is None and j is None and l is None:
        # Нет ни соседства, ни контакта до ближайшего подхода A к B.
        d=min(x)-1
        assert not d<1
        return d, State(n,tuple(a-d for a in x),recolour(c,None,s) if d%2 else c), (None,None,'',None)
    out=1 if s==1 else 2
    inc=3-out
    op=''; tag=None; e=i
    if i is not None:
        if c[i]==c[-1]==out:  # A|B
            op='split-out'; tag=i
            x=tuple(n if a==0 else a for a in x); n=n+1
        elif c[i]==c[-1]==inc:  # B|A
            op='split-in'; tag=i; e=None
            x=tuple(a+1 for a in x); n=n+1
    elif j is not None and c[j]==c[-1]==inc:
        op='merge-in'; tag=e=j
        x=tuple(a-1 for a in x); n=n-1
    elif l is not None and c[l]==c[-1]==out:
        op='merge-out'; tag=l
        x=tuple(F(0) if a==n-1 else a for a in x); n=n-1
    y=tuple(n-1 if a==0 else a-1 for a in x)
    sample=y if s==1 else x
    c=recolour(c,sample.index(0) if 0 in sample else None,s)
    return F(1),State(n,y,c),(i,e,op,tag)


def affine(z,w):
    assert z.c==w.c
    def f(a,b): return F(a.a,b.a-a.a)
    return State(f(z.n,w.n),tuple(map(f,z.x,w.x)),z.c)


def pair(z,w,s,t,writer,phase):
    assert z[:2]==w[:2] and [i for i in range(6) if z.c[i]!=w.c[i]]==[2]
    d,u,ev=tick(z,s)
    f,v,ev2=tick(w,s)
    assert ev==ev2 and d==f and ev[3]!=2
    if writer:
        writer.writerow((s,phase,t,d,z.n,*z.x,*(''.join(map(str,y.c)) for y in (z,w)),*ev))
    return u,v,t+d


def prove(s,writer):
    anchor,r,tau,beta={1:(23,24,26,8),-1:(26,33,39,12)}[s]
    z,w=start(U,s),start(V,s)
    t=F(0)
    while t<anchor:
        z,w,t=pair(z,w,s,t,writer,'prefix')
    assert t==anchor
    z0,w0=z,w
    for _ in range(r):
        z,w,t=pair(z,w,s,t,None,None)
    h,k=affine(z0,z),affine(w0,w)
    def next_k(y): return F(y.a+y.b,y.b)
    expected=State(next_k(h.n),tuple(map(next_k,h.x)),h.c)
    assert h.n.b==k.n.b==4 and h.x==k.x
    t=F(0)
    for _ in range(r):
        h,k,t=pair(h,k,s,t,writer,'block')
    assert h==expected and k==expected._replace(c=w.c) and t==F(tau,beta)
    print(f's={s:+d}, anchor={anchor}, events={r}, block dt={t}, dL=4')


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Запускать без -O')
    with Path(__file__).with_name('blind.csv').open('w',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow('sign phase t dt L x0 x1 x2 x3 x4 cU cV T E action tag'.split())
        for s in (1,-1): prove(s,writer)
