"""python field.py witness_pair.csv > field.csv (no external dependencies).
Post-L^-1 states only. The next W gate, in the configuration W=1 R=0,
tests a carrier immediately after I. The sum covers all candidate A tags.
The oscillator uses s=-1 and gamma=1/2 as in Parts_906/src/hybrid.py.
"""
import csv,sys,cmath,math
from collections import Counter
from functools import lru_cache
def perm(m):
    p=(0,5,0,0,1,4) if m&5 and m&10 else (0,4,0,0,1,5)
    return p[m&5]+2*p[(m&10)>>1]
L=bytes(map(perm,range(16)))+bytes(240)
def rotate(w):
    return min(w[i:]+w[:i] for i in range(len(w)))
@lru_cache(maxsize=200000)
def step(w):
    z=bytes((a&5)|(b&10) for a,b in zip(w[-1:]+w[:-1],w))
    if (z[-1],z[0]) in [(1,2),(8,4)]:z=z[-1:]+z[:-1]
    y=bytearray();e=0;i=0
    while i<len(z):
        a,b=z[i],z[(i+1)%len(z)]
        if (a,b)==(1,2):y.append(3);i+=1;e+=1
        elif (a,b)==(8,4):y.append(12);i+=1
        elif a==3:y.extend([1,2])
        elif a==12:y.extend([8,4]);e+=1
        else:y.append(a);e+=bool(a&5 and a&10)
        i+=1
    W=sum(bool(m&5 and m&10 and (m&5)!=((m&10)>>1)) for m in y)
    return rotate(bytes(y).translate(L)),e,W
hist=Counter()
r=cmath.exp(1j)
with open(sys.argv[1]) as f:
    for row in csv.DictReader(f):
        assert row['dir']=='-1'
        x,y=(rotate(bytes(int(c,16) for c in row[k])) for k in ('postL','alt'))
        origin=x,y
        h=int(row['first_I']);R=int(row['return_step'])
        a=0j; impulses=[];gates=[];first=None;firstW=None;peak=0
        for t in range(R):
            d=len(y)-len(x)
            x,m,u=step(x);y,n,v=step(y)
            assert m==n
            delta=d-(len(y)-len(x))
            a=r*a+(r-1)*delta/2
            peak=max(peak,abs(a))
            if delta:
                if first is None:first=t
                impulses.append(delta)
            if u!=v:
                if firstW is None:firstW=t+1
                gates.append(v-u)
        assert (x,y)==origin
        hist[(R,h,first,firstW,tuple(impulses),tuple(gates),round(peak,12),round(abs(a),12))]+=1
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow('period first_I first_force first_sumW impulses_different_only dsumW_different_only peak_separation end_separation cases'.split())
for k,n in sorted(hist.items()):w.writerow([*k,n])
for (R,h,i,j,d,u,peak,end),count in hist.items():
    assert i==h and j==h+1 and d[0]==u[0] and abs(d[0])==1
    assert sum(d)==sum(u)==0 and end>0
print("Cases:",sum(hist.values()),"end separation:",min(k[-1] for k in hist),max(k[-1] for k in hist),file=sys.stderr)
