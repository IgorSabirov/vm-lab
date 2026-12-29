"""Verify recurrence certificates against a literal dense labelled simulator.
python3 -B validate.py result S
"""
import dense
from dense import *
import csv,json,sys
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
dst=Path(sys.argv[1]);dst.mkdir(parents=True,exist_ok=True)
def canon(z):
    i=next(i for i,(d,a,b) in enumerate(z) if b==0)
    return z[i:]+z[:i]
def coords(z,s):
    z=canon(z);a={};b={}
    for i,(d,u,v) in enumerate(z):
        if u is not None:a[u]=((s*i)%len(z),d%2+2*(d//4%2))
        if v is not None:b[v]=((s*i)%len(z),d//2%2+2*(d//8))
    y=[a[i] for i in range(len(a))]+[b[i] for i in range(len(b))]
    return len(z),[v[0] for v in y],[v[1] for v in y]
def profile(a,law,T=2048):
    s=a['sign'];word=a['word'];z=parse(word)
    op=step
    p=sum(u is not None for d,u,v in z);q=sum(v is not None for d,u,v in z)
    first=canon(z);period=0
    meet=defaultdict(list);ls=[];bd={};hcounts=[]
    if 'delta_L' in a:
        b,g,r,d=a['anchor'],a['delta_L'],a['duration0'],a['duration_slope']
        h=a['passages_per_pair']
        if d:assert Fraction(a['kappa'])==Fraction(g**2,d)==Fraction(d,h*h)
        else:
            assert a['kappa']=='inf'
            T=512

        ls0,y0,c0=a['state']
        nb=5 if law in ('S','V','F') else 0
        for k in range(nb+1):
            t=b+k*r+k*(k-1)*d//2
            bd[t]=[ls0+g*k,[y+k*m for y,m in zip(y0,a['delta_x'])],c0]
        if nb:T=max(T,t+1)
        elif t>=T:bd.clear()
    for t in range(T):
        y,z=op(z,s)
        if t in bd:assert tuple(bd[t])==coords(y,s)
        if 'delta_L' in a and d==0 and t>=b and (t-b)%r==0:assert len(y)==ls0+(t-b)//r*g
        ls.append(len(y))
        for m,u,v in y:
            if u is not None and v is not None:meet[u,v].append((t,format(m,'X')))
        if not period and canon(z)==first:period=t+1
    if 'delta_L' in a:
        for ix,row in enumerate(a['contacts'] if nb else []):
            times=[(k*r+k*(k-1)*d//2+b+t+k*dt,m) for k in range(5) for t,dt,m in row]
            assert times==[v for v in meet[divmod(ix,q)] if b<=v[0]<max(bd)]
            hcounts.append(len(times))
        assert not period
    else:assert period==a['bounded_period']
    if word=='3' and law=='S':
        tseries=[k*(k+1) if i==0 else (k+1)*(k+2)-1 for k in range(T) for i in (0,1)]
        assert [t for t in tseries if t<T]==[t for t,m in meet[0,0]]
        assert all(ls[k*(k+1)]==2*k+1 for k in range(T) if k*(k+1)<T)
    for t in range(T):_,z=op(z,-s)
    assert canon(z)==first
    for t,l in enumerate(ls):
        if t<=256:L.writerow([word,s,law,t,l])
    for (u,v),ev in sorted(meet.items()):
        for (t,m) in ev:M.writerow([word,s,law,u,v,t,m])
    focus=meet[0,int(word.startswith('23'))][:8]
    ds=[t0-2*t1+t2 for (t0,_),(t1,_),(t2,_) in zip(focus,focus[1:],focus[2:])]
    W.writerow([word,s,law,p,q,a['kappa'],period,min(ls),max(ls),a.get('anchor',0),a.get('delta_L',0),a.get('duration0',0),a.get('duration_slope',0),a.get('passages_per_pair',''),T,len(bd),sum(hcounts),' '.join(str(t) for t,m in focus),''.join(m for t,m in focus),' '.join(map(str,ds))])
code=sys.argv[2];dense.law=code
with (dst/(code+'_summary.csv')).open('w')as r,(dst/(code+'_lengths.csv')).open('w')as sl,(dst/(code+'_contacts.csv')).open('w')as sm:
    W=csv.writer(r);L=csv.writer(sl);M=csv.writer(sm)
    W.writerow('word sign law p q kappa tagged_period min_L max_L anchor g b d h T boundaries contacts_in_5_blocks times masks second_differences'.split())
    L.writerow('word sign law t length'.split())
    M.writerow('word sign law A B t mask'.split())
    for a in json.load((dst/(code+'_certificates.json')).open()):
        profile(a,code)
