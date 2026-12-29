"""Rechallenge the same positions at every phase. Test the mechanism independently of availability of active inputs."""
import sys,csv
from pathlib import Path
from collections import Counter
sys.path.insert(0,'.')
from Aim_Check_906 import *
d=Path(sys.argv[1]);d.mkdir(exist_ok=True,parents=True)
def result(a):
    for u,v in product((1,2),repeat=2):
        t=setcell(setcell(a,R,u),Q,v)
        m=run(t,6)
        b=step(m)
        y=step(b)[R]
        if y!=2*(v==1):return 0
    for u,v in product((1,2),repeat=2):
        t=setcell(setcell(a,R,u),Q,v)
        m=run(t,6)
        b=step(m)
        if (m[M]==3)!=(u==v) or rule(b,R)!=(u!=v):return 1
    for u,v in product((1,2),repeat=2):
        t=setcell(setcell(a,R,u),Q,v)
        m=run(t,6)
        for c in range(4):
            b=step(setcell(m,M,c))
            if rule(b,R)!=(c!=3) or (step(b)[R]==2*(v==1))!=((c==3)==(u==v)):return 2
    return 3
with (d/'phases.csv').open('w') as f:
 w=csv.writer(f);w.writerow('u v offset R Q M any3 natural_active grade pulse_stays_on_original_orbits'.split())
 seen=set();data=[]; states=[]
 for (u,v),n in zip(product([1,2],repeat=2),[704,248,114,554]):
    a=start(u,v)
    for i in range(n):
        assert a not in seen;seen.add(a)
        states.append((u,v,i,a));a=step(a)
    assert a==start(u,v)
 for u,v,i,a in states:
    grade=result(a)
    active=a[R] in (1,2) and a[Q] in (1,2)
    close=all(setcell(a,R,j) in seen for j in (1,2))
    row=[u,v,i,a[R],a[Q],a[M],int(3 in a),int(active),grade,int(close)]
    w.writerow(row);data.append(row)
    if grade==3:print('strict',row)
 print('grades',Counter(r[-2] for r in data),'active',Counter(r[-2] for r in data if r[-3]),'active free',Counter(r[-2] for r in data if r[-3] and not r[-4]))
 print('active and closed',Counter(r[-2] for r in data if r[-3] and r[-1]))
