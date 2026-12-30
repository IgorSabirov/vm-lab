"""Control family, adapted from PairClock_906/affine.py. Every comparison checked for all k."""
import json,sys,csv
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import dense
from dense import parse,step
class Aff:
    __slots__=('a','b')
    def __init__(self,a,b=0):self.a=a;self.b=b
    def __neg__(self):return Aff(-self.a,-self.b)
    def __add__(self,o):return Aff(self.a+o.a,self.b+o.b) if isinstance(o,Aff) else Aff(self.a+o,self.b)
    __radd__=__add__
    def __sub__(self,o):return self+-o
    def __rsub__(self,o):return -self+o
    def __lt__(self,o):
        d=self-o
        if d.a<0:assert d.b<=0;return True
        assert d.b>=0;return False
    def __eq__(self,o):
        d=self-o
        if not d.a:assert not d.b;return True
        assert d.a*d.b>=0;return False
    def __mod__(self,m):
        assert m==2 and self.b%2==0
        return self.a%2
    def __repr__(self):return str((self.a,self.b))

# Coordinates measured in order opposite A motion for both signs. Sorted by tags, all A, then B.
def start(z,s):
    y=step(parse(z),s)[0];n=len(y);a={};b={}
    for i,(m,u,v) in enumerate(y):
        if u!=None:a[u]=(s*i,(m&1)+(m>>1&2))
        if v!=None:b[v]=(s*i,(m>>1&1)+(m>>2&2))
    x=[a[i] for i in range(len(a))]+[b[i] for i in range(len(b))]
    return len(a),(n,tuple((i-b[0][0])%n for i,c in x),tuple(c for i,c in x))
S=(0,1,2,3)
V={1:(0,2,3,1),-1:(0,3,1,2)}
def setlaw(code):
    global S,V
    dense.law=code
    fixed=(0,1,2,3)
    swap=(0,2,1,3)
    S=swap if code in 'SXG' else fixed
    V={s:(swap if code in 'SY' else fixed)for s in (1,-1)}
    if code in 'VG':V={1:(0,2,3,1),-1:(0,3,1,2)}
def mod(x,n):
    if x<0:x=x+n
    elif not x<n:x=x-n
    assert not x<0 and x<n
    return x
def tick(z,p,s):
    n,x,c=z;m=len(x);a=range(p);b=range(p,m)
    near=False;delay=n;co=[False]*m;acts=[]
    for i in a:
        for j in b:
            d=mod(x[i]-x[j],n)
            if d<delay:delay=d
            if d==0:co[i]=co[j]=True
            if d==0 or d==1 or d==n-1:near=True
    if not near:
        dt=delay-1
        assert not dt<1
        return dt,(n,tuple(mod(u-dt,n) if i<p else u for i,u in enumerate(x)),tuple(S[v] if dt%2 else v for v in c)),[0,0,0,0]
    # elementary I. Start with origin at B0 unless the seam is merged.
    out=1 if s==1 else 2
    offset=0;shift=[0]*m;delta=0;counts=[0,0,0,0]
    for i in a:
        for j in b:
            if c[i]!=c[j] or c[i]==3:continue
            l,r=(i,j) if c[i]==out else (j,i)
            if x[i]==x[j]:
                acts.append((l,r,1));counts[int(c[i]!=out)]+=1
            elif not co[i] and not co[j] and mod(x[r]-x[l],n)==1:
                acts.append((l,r,-1));counts[2+int(c[i]!=out)]+=1
                if x[r]==0:offset=1
    w=[mod(u+offset,n) for u in x]
    for l,r,change in acts:
        if change==1:shift[r]+=1
        else:assert w[r]==w[l]+1
        for j in range(m):
            if w[l]<w[j]:shift[j]+=change
        delta+=change
    n=n+delta
    y=[w[i]+shift[i] for i in range(m)]
    for u in y:assert not u<0 and u<n
    after=[mod(u-y[p],n) for u in y]
    xx=tuple(mod(u-1,n) if i<p else u for i,u in enumerate(after))
    sample=xx if s==1 else after
    hit=[False]*m
    for i in a:
        for j in b:
            if sample[i]==sample[j]:hit[i]=hit[j]=True
    cc=tuple((V[s] if hit[i] else S)[v] for i,v in enumerate(c))
    return 1,(n,xx,cc),counts

def prove(z,zn,r,p,s):
    n,x,c=z;nn,xx,cc=zn
    assert c==cc and nn>n
    dz=nn-n;dx=[v-u for u,v in zip(x,xx)]
    formal=(Aff(n,dz),tuple(Aff(u,v) for u,v in zip(x,dx)),c)
    dt=Aff(0);cnt=[0]*4;steps=[]
    q=len(c)-p
    calendars=[[] for _ in range(p*q)]
    crossing=[0]*(p*q)
    for i,u in enumerate(formal[1]):
        assert not u<0 and u<formal[0]
        for j in range(i):
            if (j<p)==(i<p):assert not u==formal[1][j]
    for _ in range(r):
        N,Y,C=formal
        u,formal,change=tick(formal,p,s)
        for i in range(p):
            for j in range(p,p+q):
                ix=i*q+j-p
                if Y[i]==Y[j]:
                    mask=(C[i]&1)+4*(C[i]//2)+2*(C[j]&1)+8*(C[j]//2)
                    calendars[ix].append([dt.a,dt.b,format(mask,'X')])
                    crossing[ix]+=mask!=(12 if s==1 else 3)
                elif (C[i]==C[j]==(2 if s==1 else 1) and mod(Y[i]-Y[j],N)==1 and
                     all(Y[k]!=Y[i] for k in range(p,p+q)) and all(Y[k]!=Y[j] for k in range(p))):
                    crossing[ix]+=1
        dt+=u;cnt=[i+j for i,j in zip(cnt,change)]
        steps.append([u.a,u.b] if isinstance(u,Aff) else [u,0])
    assert formal==(Aff(nn,dz),tuple(Aff(u,v) for u,v in zip(xx,dx)),c)
    assert dt.b>=0 and dt.a>0 and dz==sum(cnt[:2])-sum(cnt[2:])
    if dt.b: assert len(set(crossing))==1 and crossing[0]*dz==dt.b
    return dict(passages_per_pair=crossing[0],contacts=calendars,period_blocks=r,delta_L=dz,delta_x=dx,duration0=dt.a,duration_slope=dt.b,counts=cnt,kappa=str(Fraction(dz*dz,dt.b)) if dt.b else "inf",durations=steps)
def find(z,s,limit=3000):
    # Fixed candidate periods following exploratory inspections of tagged recurrences.
    if s==-1 and dense.law in ("G","X"):
        plan={"G":{"2330":(4040,960),"23302330":(4080,1920)},
              "X":{"2330":(1000,2700),"2303":(1000,2700),"23302330":(1000,5400)}}[dense.law]
        if z in plan:
            a,r=plan[z]
            p,x=start(z,s);t=0
            for i in range(a+r):
                if i==a:t0,x0=t,x
                dt,x,_=tick(x,p,s);t+=dt
            cert=prove(x0,x,r,p,s)
            assert cert['duration0']==t-t0
            return dict(word=z,sign=s,anchor=t0,state=x0,p=p,**cert)
    p,x=start(z,s)
    seen=defaultdict(list);series=[];t=0
    for index in range(limit):
        n,ys,c=x
        # Candidate generation uses colors, labelled circular order and tight gaps.
        key=(c,tuple(sorted(range(len(ys)),key=ys.__getitem__)),tuple((i,j,mod(u-v,n)) for i,u in enumerate(ys[:p]) for j,v in enumerate(ys[p:]) if mod(u-v,n)<2))
        for prev in reversed(seen[key][-8:]):
            t0,x0=series[prev]
            if x==x0:return dict(word=z,sign=s,anchor=t0,state=x0,p=p,bounded_period=t-t0,kappa="0")
            if n<=x0[0]:continue
            try:result=prove(x0,x,index-prev,p,s)
            except AssertionError:continue
            assert result['duration0']==t-t0
            return dict(word=z,sign=s,anchor=t0,state=x0,p=p,**result)
        seen[key].append(index);series.append((t,x));dt,x,_=tick(x,p,s);t+=dt
    return dict(word=z,sign=s,checked_blocks=limit)
if __name__=='__main__':
    out=[]
    code=sys.argv[2];setlaw(code)
    for z in ('2330','2303','906','906834','3','33','23302330'):
        for s in (1,-1):
            a=find(z,s)
            print({k:v for k,v in a.items() if k not in ('durations','contacts')},flush=True)
            out.append(a)
    json.dump(out,open(Path(sys.argv[1])/(code+'_certificates.json'),'w'),indent=1)
