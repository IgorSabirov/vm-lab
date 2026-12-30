"""Vacuum mode driven by D along one deterministic G path; no measurements between steps."""
from event import *
import mpmath as mp
mp.mp.dps=60
def key(d):
    # alpha is a polynomial in exp(-i*s) divided by two. Save autocorrelation coefficients.
    x=[0];q=[]
    for h in d:
        x=[-h,x[0]+h]+x[1:]
        q.append(tuple(sum(a*b for a,b in zip(x,x[i:]))for i in range(len(x))))
    return tuple(q)
def p(u):
    n=(u[0]+2*sum(u[i]*mp.cos(i) for i in range(1,len(u))))/4
    return n*mp.exp(-n)
allkeys={}
values={};pulses=[]
for r in csv.DictReader(open(out/'observed.csv')):
    w,s=r['word'],int(r['sign'])
    d=list(map(int,r['D'].split()))
    t=key(d)
    for a in t:
        if a not in values:values[a]=p(a)
    z=complex(float(r['alpha_re']),float(r['alpha_im']))
    assert abs(values[t[-1]]-abs(z)**2*math.exp(-abs(z)**2))<1e-12
    allkeys[w,s]=t
    pulses.append([w,s,*[mp.nstr(values[a],21)for a in t]])
for k in range(1,9):
    a=sorted((x,y)for y,x in values.items()if len(y)==k+1)
    if len(a)>1:
        gap=min(y[0]-x[0]for x,y in zip(a,a[1:]))
        print(k,len(a),mp.nstr(gap,10));assert gap>mp.mpf('1e-30')
writer('pulses','word sign t1 t2 t3 t4 t5 t6 t7 t8',pulses)
