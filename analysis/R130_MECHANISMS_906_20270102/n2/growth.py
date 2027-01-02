"""Sparse exact evolution for inactive lower D. A symbolic step is accepted
only when every comparison and time parity holds for all integer h >= 0."""
from collections import Counter,defaultdict
from functools import total_ordering
import csv,math,sys
from fractions import Fraction
from pathlib import Path
base=Path.cwd()
class Unknown(Exception):pass
@total_ordering
class F:
    __slots__=('a','b')
    def __init__(self,a,b=0):self.a=a;self.b=b
    def __add__(self,o):return F(self.a+o.a,self.b+o.b) if type(o)==F else F(self.a+o,self.b)
    __radd__=__add__
    def __neg__(self):return F(-self.a,-self.b)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return (-self)+o
    def __mul__(self,o):assert type(o)==int;return F(self.a*o,self.b*o)
    __rmul__=__mul__
    def __lt__(self,o):
        d=self-o
        if d.a<0 and d.b<=0:return True
        if d.a>=0 and d.b>=0:return False
        raise Unknown()
    def __eq__(self,o):
        d=self-o
        if d.a==d.b==0:return True
        if d.a*d.b>=0 and d.a!=0:return False
        raise Unknown()
    def __and__(self,n):
        assert n==1
        if self.b&1:raise Unknown()
        return self.a&1
    def __repr__(self):return f'{self.a}+{self.b}h'

def mod(p,n):
    if p<0:p=p+n
    if p>=n:p=p-n
    assert 0<=p<n
    return p
def norm(N,l):
    ordered=sorted(l)
    out=[]
    for p,c in ordered:
        if out and out[-1][0]==p:
            assert not c&out[-1][1]
            out[-1]=(p,c|out[-1][1])
        else:out.append((p,c))
    i=min(range(len(out)),key=lambda i:[x[1] for x in out[i:]+out[:i]])
    a=out[i][0]
    return (N,tuple((p-a,c) for p,c in out[i:])+tuple((N+p-a,c) for p,c in out[:i]))
def swap(c):return (c&240)|((c&3)<<2)|((c&12)>>2)
def paint(c,s):
    return swap(c)^((c&(12 if s>0 else 3)) if (c&5) and (c&10) else 0)
def slide(N,items,s,dt=1,free=False):
    a=[]
    for p,u in items:
        c=(swap(u) if (dt&1) else u) if free else (paint(u,s) if s<0 else u)
        if c&85:a.append((mod(p-s*dt,N),c&85))
        if c&170:a.append((p,c&170))
    N,l=norm(N,a)
    if s>0 and not free:return norm(N,[(p,paint(c,s)) for p,c in l])
    return N,l
def start(u,v,s):
    x=norm(2,[(p,c) for p,c in enumerate([u,v]) if c])
    assert all(int(bool(u&mask))+int(bool(v&mask))<=1 for mask in (80,160))
    return slide(*x,s) if s<0 else x
def tick(X,s):
    N,l=X
    ds=[mod((a-b)*s,N) for a,x in l if x&5 for b,y in l if y&10]
    if all(1<d<N-1 for d in ds):
        dt=min(ds)-1
        return slide(N,l,s,dt,True),dt
    if (l[-1][1],l[0][1]) in ((1,2),(8,4)) and l[-1][0]==N-1:
        l=((0,l[-1][1]),)+tuple((p+1,c) for p,c in l[:-1])
    i=0;j=0;z=[]
    while i<len(l):
        p,c=l[i]
        if c in (3,12):
            a,b=(1,2) if c==3 else (8,4)
            z.extend(((p+j,a),(p+1+j,b)))
            j+=1
        elif i+1<len(l) and (c,l[i+1][1]) in ((1,2),(8,4)) and l[i+1][0]==p+1:
            z.append((p+j,c|l[i+1][1]));i+=1;j-=1
        else:z.append((p+j,c))
        i+=1
    return slide(N+j,z,s),1
def shape(X):return tuple(c for p,c in X[1])
def numbers(X):return (X[0],)+tuple(p for p,c in X[1])
def certify(X,Y,s,p):
    if Y[0]<=X[0] or shape(X)!=shape(Y):return
    def span(x,y):return F(x,y-x)
    V=(span(X[0],Y[0]),tuple((span(x,y),c) for (x,c),(y,d) in zip(X[1],Y[1])))
    assert V[0].b>0
    gaps=[V[1][i+1][0]-V[1][i][0] for i in range(len(V[1])-1)]+[V[0]-V[1][-1][0]]
    if any(v.a<1 or v.b<0 for v in gaps):return
    Z=V;t=F(0);seq=[]
    try:
        for i in range(p):
            prev=Z[0];Z,dt=tick(Z,s);t+=dt
            if (Z[0]-prev).b:raise AssertionError()
            if Z[0]!=prev:seq.append((t.a,t.b,(Z[0]-prev).a))
        if shape(Z)!=shape(V):return
        for a,b in zip(numbers(V),numbers(Z)):
            if a.a+a.b!=b.a or a.b!=b.b:return
    except Unknown:return
    assert t.a>0 and t.b>0
    return (t.a,t.b,Y[0]-X[0],tuple(seq))
def find(u,v,s,horizon):
    X=start(u,v,s)
    states=[];idx=defaultdict(list);time=0;times=[];changes=[]
    for i in range(horizon):
        # A triple of equal first differences is only a way to propose a candidate.
        c=shape(X);q=idx[c]
        for j in reversed(q):
            a=2*j-i
            if a<0:break
            if X[0]<=states[j][0] or shape(states[a])!=c:continue
            if not all(x+y==2*z for x,y,z in zip(numbers(X),numbers(states[a]),numbers(states[j]))):continue
            cert=certify(states[a],states[j],s,i-j)
            if cert:return (times[a],states[a][0],a,i-j,*cert,tuple((t,d) for t,d in changes if t<=times[a]))
        q.append(i);states.append(X);times.append(time)
        old=X[0];X,dt=tick(X,s);time+=dt
        if X[0]!=old:changes.append((time,X[0]-old))
def rows():
    return [tuple(map(int,r)) for r in list(csv.reader((base/'scan.csv').open()))[1:]]
def lower(c):return (c&15)|(16 if c&80 else 0)|(32 if c&160 else 0)
def run(T=500):
    data=rows(); cache={};bad=[];weights=Counter();results=[]
    assert sum(r[2] for r in data if not r[6])==1348
    for u,v,w,s,m,k,p,*rest in data:
        if p:continue
        uu,vv=sorted([lower(u),lower(v)])
        key=(uu,vv,s)
        if key not in cache:cache[key]=find(*key,T)
        c=cache[key]
        if not c:bad.append(key);continue
        t0,L0,pre,period,A,B,d,events,changes=c
        weights[s,m,k,Fraction(2*d*d,B)]+=w
        results.append((u,v,w,s,m,k,uu,vv,t0,L0,pre,period,A,B,d,str(events),str(changes)))
    with (base/'cert.csv').open('w',newline='') as f:
        out=csv.writer(f);out.writerow('u v weight s m k reduced_u reduced_v t0 L0 pre macro_period A B d events prefix'.split());out.writerows(results)
    assert not bad and len(results)==676 and len(cache)==316
    print('states',len(data),'reduced nonreturn rays',len(cache),'certified',len(results),'bad',len(bad),'unique bad',len(set(bad)))
    print('bad (first 40)',list(dict.fromkeys(bad))[:40])
    print('maxima',*[max(r[i] for r in results) for i in (8,9,10,11,12,13,14)])
    for key in sorted(weights):print(key,weights[key])
    print('net coefficient from accepted rays',sum(-s*math.sqrt(f)*v for (s,m,k,f),v in weights.items())/131072)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 600)
