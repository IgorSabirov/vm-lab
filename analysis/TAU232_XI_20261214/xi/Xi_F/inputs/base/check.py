"""Exact calculation for Project_Xi, 4 vertices. Only the Python standard library."""
from itertools import product
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from collections import Counter
import csv

here=Path(__file__).resolve().parent
V=range(4)
X=[(k,i,w) for k in "GD" for i in V for w in ((i-1)%4,(i+1)%4)]
def rule(bits):
    p=[]
    for k,i,w in X:
        y=('G',w,i) if k=='D' else ('D',(i+2)%4,(w+2*bits[i])%4)
        p.append(X.index(y))
    assert sorted(p)==list(range(16))
    return p
def cycles(p):
    out=[]
    seen=set()
    for i in range(16):
        if i in seen: continue
        c=[]
        while i not in seen:
            c.append(i)
            seen.add(i)
            i=p[i]
        out.append(c)
    return out
def advance(x,p):
    r=[0]*16
    for i,j in enumerate(p):r[j]=x[i]
    return r
def end(x):
    return tuple(x[i]+x[i+1] for i in range(0,16,2))
def boundary(y):
    # Each end is an edge P -> C, in order G0...G3,D0...D3
    return tuple(-y[i]-y[i+4] for i in V)+(y[0]+y[2],y[1]+y[3],sum(y[4:]))
def closed(y):
    return any(y) and not any(boundary(y))
def hidden(p):
    # Exact RREF for ker(P-I) intersect ker(pi). Normalize first entry to 1.
    m=[[F(int(i==j)-int(p[i]==j)) for j in range(16)] for i in range(16)]
    m.extend([[F(int(j//2==u)) for j in range(16)] for u in range(8)])
    piv=[]
    for j in range(16):
        i=len(piv)
        k=next((k for k in range(i,len(m)) if m[k][j]),None)
        if k is None:continue
        m[k],m[i]=m[i],m[k]
        m[i]=[v/m[i][j] for v in m[i]]
        for k in range(len(m)):
            if k!=i and m[k][j]:
                m[k]=[a-m[k][j]*b for a,b in zip(m[k],m[i])]
        piv.append(j)
    free=sorted(set(range(16))-set(piv))
    if not free:return None
    assert len(free)==1
    f=free[0]
    h=[F(1)]*16
    for i,j in enumerate(piv):h[j]=-m[i][f]
    h=[x/h[0] for x in h]
    assert set(h)=={-1,1} and not any(end(h))
    h=list(map(int,h))
    assert advance(h,p)==h
    return h
def word(bits):return ''.join(map(str,bits))
def run():
    rules={word(b):rule(b) for b in product((0,1),repeat=4)}
    H={k:h for k,p in rules.items() if (h:=hidden(p)) is not None}
    assert set(H)=={'0000','1111'}
    assert H['0000']==[1,-1]*4+[-1,1]*4
    assert H['1111']==[1,-1,-1,1]*4
    rows=[]
    traces=[]
    start={}
    for k,p in rules.items():
        sizes=sorted(map(len,cycles(p)),reverse=True)
        L=lcm(*sizes)
        history={}
        for base,h in H.items():
            ys=[]
            x=h[:]
            for t in range(L):
                y=end(x)
                ys.append(y)
                traces.append([k,base,t,*y,*boundary(y),int(closed(y))])
                x=advance(x,p)
            assert x==h
            history[base]=ys
            get=lambda t:ys[t%L]
            g=get(2)[:4]
            b=list(map(int,k))
            for i in V:
                f=1 if base=='0000' else -(-1)**i
                assert g[i]==f*2*(b[i-1]-b[(i+1)%4])
                s=1 if base=='0000' else -1
                assert get(4)[i]==s*(1-b[i]-b[(i+2)%4])*g[i]
            assert get(3)==g+tuple(-x for x in g)
            assert get(4)[4:]==get(3)[4:] and get(5)[:4]==get(4)[:4]
            good=sum(a!=b for a,b in zip(k,base))==1
            repeat=[i for i in range(L) if any(get(i)) and get(i)==get(i+1)]
            pair=[i for i in range(L) if closed(get(i)) and closed(get(i+1))]
            assert (get(3)==get(4)==get(5) and any(get(4)))==good
            assert closed(get(4))==bool(repeat)==bool(pair)==good
            if base=='0000': assert (len(sizes)==1)==good
            rows.append([k,base,'+'.join(map(str,sizes)),L,int(closed(get(4))),
                         ' '.join(map(str,repeat)), ' '.join(map(str,pair))])
        for u,v in zip(*history.values()):
            assert tuple(map(abs,u))==tuple(map(abs,v))
        if k=='1000':
            assert history['0000'][:4]==history['1111'][:4]
            assert history['0000'][4]!=history['1111'][4]
            print('1000, step 4', {s:v[4] for s,v in history.items()})
            start=history
    def save(name,fields,items):
        with (here/name).open('w',newline='',encoding='utf8') as f:
            w=csv.writer(f)
            w.writerow(fields)
            w.writerows(items)
    save('modes.csv',['kind','i','w','h_T','h_T0'],[(*v,a,b) for v,a,b in zip(X,*H.values())])
    save('test.csv',['rule','reference','cycles','period','closed_t4','intervals_equal_nonzero','intervals_closed'],rows)
    save('flow.csv',['rule','reference','t',*[k+str(i) for k in 'GD' for i in V],
         'P0','P1','P2','P3','C02','C13','CD','closed_nonzero'],traces)
    for r in H: print('reference',r,[x[0] for x in rows if x[1]==r and x[4]])
    print(len(rows),'pairs,',len(traces),'time points. All assertions passed.')
    return start
if __name__=='__main__':run()
