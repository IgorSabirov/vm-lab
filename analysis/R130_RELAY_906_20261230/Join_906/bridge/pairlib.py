"""Finite witnesses and exact criterion for a two-sample one-bit detector. No dependencies."""
import sys,math,csv,itertools
from pathlib import Path
from collections import Counter
from functools import lru_cache
if not __debug__: raise RuntimeError('run with assertions enabled')
def tab(out,name,cols,rows):
    with (out/(name+'.csv')).open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
P=tuple(''.join(p) for p in itertools.permutations('123'))
port=tuple((s,t) for s,t in itertools.product(P,repeat=2) if s.index('2')==t.index('2'))
rules=sorted((x,y,u,v) for (x,u),(y,v) in itertools.product(port,repeat=2))
assert len(rules)==144
def app(p,c):return int(p[c-1])
def inv(p,c):return p.index(str(c))+1
def fg(s,t,g,c,d):
    if d<0:c=inv(t,c)
    for _ in range(g-1):c=(app if d>0 else inv)(s,c)
    return app(t,c) if d>0 else c
def mix(z,r,d):
    return [tuple((h[0],(app if d>0 else inv)(r[(2 if a and b else 0)+i],h[1])) if h else () for i,h in enumerate((a,b))) for a,b in z]
def shift(z,d):return [(z[(i+d)%len(z)][0],b) for i,(a,b) in enumerate(z)]
def sym(z):return ''.join(format(((a[1]&1)+4*(a[1]>>1) if a else 0)+((b[1]&1)*2+8*(b[1]>>1) if b else 0),'X')for a,b in z)
def walk(z,r,d):
    front=2 if d>0 else 1
    def test(l,h):
        (a,b),(u,v)=l,h
        if a and v and not b and not u and a[1]==v[1]==1:return a,v
        if b and u and not a and not v and b[1]==u[1]==2:return u,b
    if test(z[-1],z[0]):z=z[-1:]+z[:-1]
    y=[];i=0;event=None
    while i<len(z):
        a,b=z[i]
        m=test(z[i],z[i+1]) if i+1<len(z) else None
        if m:
            if m[0][1]==front:event=m
            y.append(m);i+=2;continue
        if a and b:
            if not a[1]==b[1]==front:event=a,b
            if a[1]==b[1] and a[1] in (1,2):
                y.extend([(a,()),((),b)][::1 if a[1]==1 else -1])
            else:y.append((a,b))
        else:y.append((a,b))
        i+=1
    return (mix(shift(y,1),r,1) if d==1 else shift(mix(y,r,-1),-1)),event
def make(i,d,g,c,u,v): # one measured carrier, two opposing partners, one behind seam
    z=[[(),()] for _ in range(g+3)]
    z[0][i]=(1,c);z[0][1-i]=(2,u)
    z[(-d if i==0 else d)*g][1-i]=(3,v)
    return list(map(tuple,z))
