"""Audit-visible R131 interface. Inputs E_release and x stay distinct from G3."""
from collections import Counter
import math
from dataclasses import dataclass

def unit(p):
    if not math.isfinite(p) or not -1e-12<=p<=1+1e-12:
        raise ValueError(f'not a probability: {p}')
    return min(1.,max(0.,p))

def observe(trace,control,s,port_limit,channel):
    """Row j=0 is preserved for the length identity, not included in the old window."""
    if s not in (1,-1) or len(trace)!=9 or len(control)!=9 or port_limit<=0:
        raise ValueError('bad sign, lengths or capacity')
    def signals(rows):
        last=24.
        for p,S,J,N in rows:
            if not all(map(math.isfinite,(S,J,N))) or min(S,J)<-1e-11 or S+J>port_limit+1e-11:
                raise ValueError('invalid split/merge means')
            if abs((N-last)-(S-J))>1.e-10:raise ValueError('length mismatch')
            yield unit(p),s*(S-J)
            last=N
    moves=list(zip(signals(trace),signals(control)))
    if channel=='trigger':
        return sum(abs(a[0]-b[0]) for a,b in moves[1:])/8
    if channel=='drive':
        return unit(sum(abs(a[1]-b[1]) for a,b in moves[1:])/(16*port_limit))
    raise ValueError(channel)

@dataclass(frozen=True)
class Release:
    cut: int
    E: int
    E_next: int
    x: float
    n: int
    per_marker: float

@dataclass(frozen=True)
class History:
    word: str
    sign: int
    release: tuple
    t: tuple
    u: tuple
    total: float
    b_raw: tuple
    def normalize(self,mode,budget=None):
        if mode=='raw':goal=self.total
        elif mode=='equal':goal={'A':608.,'B':640.}[self.word]
        elif mode=='common':goal=608.
        elif mode=='anchor328' and budget and budget>0 and math.isfinite(budget):goal=budget
        else: raise ValueError('invalid mode or anchor')
        mult=goal/self.total
        return mult,tuple(mult*value for value in self.b_raw)

def compose(word,sign,E_release,x,ticks):
    """Build the immutable homogeneous joint source before optional normalization."""
    if word not in ('A','B') or sign not in (1,-1):raise ValueError('word/sign')
    if not all(len(a)==24 for a in (E_release,x,ticks)):raise ValueError('require all 24 cuts')
    if not all(v>=0 and math.isfinite(v) for v in E_release):raise ValueError('bad release')
    cuts=[];totals=Counter()
    for i,xi in enumerate(x):
        a,b=E_release[i],E_release[(i+sign)%24]
        weights=Counter(t for t in ticks[i] if t is not None)
        if len(ticks[i])!=8 or any(t<=0 or not math.isfinite(t) for t in weights):raise ValueError('markers')
        xi=unit(xi)
        v=a+(b-a)*xi
        for t,n in weights.items():totals[t]+=n*v
        cuts.append(Release(i,a,b,xi,sum(weights.values()),v))
    t=tuple(sorted(totals));u=tuple(totals[v] for v in t)
    tot=math.fsum(u)
    if not u or min(u)<=0 or not math.isfinite(tot):raise ValueError('bad source')
    return History(word,sign,tuple(cuts),t,u,tot,tuple(a/4608 for a in u))
