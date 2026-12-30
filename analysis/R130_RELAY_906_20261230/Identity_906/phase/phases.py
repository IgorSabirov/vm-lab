"""Absolute phase from the nonempty columns of a few named crossing records."""
from itertools import combinations
from collections import defaultdict
import json,csv
from math import gcd
import induct,dense
induct.setlaw('G')
word='7BC'
anchors={1:107,-1:14}
sizes={1:252,-1:15}
def pair(i):return str(i//3)+str(i%3)
def names(bits):return ' '.join(pair(i)for i in range(9)if bits>>i&1)
def collect(s):
    p,z=induct.start(word,s);t=0
    prefix=[]
    while t<anchors[s]:
        f=mask(z,p,s)
        if f:prefix.append((t,f))
        dt,z,_=induct.tick(z,p,s);t+=dt
    assert t==anchors[s]
    start=z
    for r in range(sizes[s]):
        dt,z,_=induct.tick(z,p,s)
    cert=induct.prove(start,z,sizes[s],p,s)
    n,x,c=start
    Y=(induct.Aff(n,cert['delta_L']),tuple(induct.Aff(k,d)for k,d in zip(x,cert['delta_x'])),c)
    d=induct.Aff(0);entries=[]
    for i in range(sizes[s]):
        f=mask(Y,p,s)
        if f:entries.append((d.a,d.b,f))
        u,Y,_=induct.tick(Y,p,s);d+=u
    assert (d.a,d.b)==(cert['duration0'],cert['duration_slope'])
    assert all(sum(m>>i&1 for _,_,m in entries)==cert['passages_per_pair']for i in range(9))
    return prefix,entries,d.a,d.b,cert,start
def mask(z,p,s):
    n,x,c=z;f=0
    for i in range(p):
        for j in range(p,p+3):
            h=x[i]==x[j] and not (c[i]==c[j]==(2 if s>0 else 1))
            merger=c[i]==c[j]==(2 if s>0 else 1) and induct.mod(x[i]-x[j],n)==1 and x[i]not in x[p:] and x[j]not in x[:p]
            if h or merger:f|=1<<(3*i+j-p)
    return f
bank={s:collect(s)for s in (1,-1)}
class Trace:
    def __init__(self,bits):
        self.bits=bits
        self.pre={};self.tail={}
        for s,(prefix,entries,*_)in bank.items():
            self.pre[s]=[(t,m&bits)for t,m in prefix if m&bits]
            self.tail[s]=[(a,b,m&bits)for a,b,m in entries if m&bits]
    def event(self,i):
        s=1 if i>=0 else -1
        j=i if i>=0 else -1-i
        pref=self.pre[s];tail=self.tail[s]
        if j<len(pref):t,m=pref[j]
        else:
            k,r=divmod(j-len(pref),len(tail));a,b,m=tail[r]
            d,v=bank[s][2:4]
            t=anchors[s]+k*d+v*k*(k-1)//2+a+b*k
        return (t if s==1 else -1-t),m
    def word(self,i,h):
        ts,labels=zip(*(self.event(j)for j in range(i,i+h)))
        return labels,tuple(b-a for a,b in zip(ts,ts[1:]))
    def families(self,h):
        # (first index, index stride) for the last h events in each one-sided tail.
        i0=-len(self.pre[-1])-h+1;i1=len(self.pre[1])
        groups=[(i,0)for i in range(i0,i1)]
        for s in (1,-1):
            for j in range(len(self.tail[s])):
                groups.append(((i1+j if s==1 else i0-1-j),s*len(self.tail[s])))
        for i,d in groups:
            lbl,x=self.word(i,h);l2,y=self.word(i+d,h)
            assert lbl==l2
            dx=tuple(b-a for a,b in zip(x,y))
            assert all(v>=0 for v in dx)
            yield lbl,x,dx,i,d
    def collision(self,h):
        seen=defaultdict(list)
        for lbl,x,dx,i,d in self.families(h):
            if d and not any(dx):return i,i+d
            for y,dy,j,e in seen[lbl]:
                sol=meet(x,dx,y,dy)
                if sol!=None:
                    a,b=sol
                    assert self.word(i+a*d,h)==self.word(j+b*e,h)
                    return i+a*d,j+b*e
            seen[lbl].append((x,dx,i,d))
        return None
    def minimum(self):
        for h in range(1,128):
            col=self.collision(h)
            if not col:return h,old
            old=col
        raise ValueError
def meet(x,p,y,q):
    """Find u,v>=0 with x+p*u=y+q*v. Nonnegative components in p,q."""
    first=None
    for a,b,c,d in zip(p,q,x,y):
        r=d-c
        if not a and not b:
            if r:return None
            continue
        if first is None:first=a,b,r;continue
        A,B,R=first
        e=b*A-B*a
        if e:
            u=b*R-B*r; v=a*R-A*r
            if u%e or v%e:return None
            u//=e;v//=e
            if min(u,v)<0:return None
            return (u,v) if all(c+a*u==d+b*v for a,b,c,d in zip(p,q,x,y)) else None
        if (A*r!=a*R or B*r!=b*R):return None
    if first is None:return 0,0
    A,B,R=first
    if not A:return (0,-R//B) if R<=0 and not R%B else None
    if not B:return (R//A,0) if R>=0 and not R%A else None
    g=gcd(A,B)
    if R%g:return None
    u=(R//g*pow(A//g,-1,B//g))%(B//g)
    v=(A*u-R)//B
    if v<0:
        j=-(v//(A//g));u+=j*(B//g);v+=j*(A//g)
    return u,v
def reverse_collision(tr,h):
    """Is some code admissible in both chronologies?"""
    seen=defaultdict(list)
    for lbl,x,dx,i,d in tr.families(h):
        seen[lbl].append((x,dx,i,d))
        for y,dy,j,e in seen[lbl[::-1]]:
            sol=meet(x,dx,y[::-1],dy[::-1])
            if sol!=None:
                k,l=sol
                u=i+k*d;v=j+l*e
                assert tr.word(u,h)==tuple(x[::-1]for x in tr.word(v,h))
                return u,v
    return None
def minimum(tr):
    h,p=tr.minimum();n=h
    while reverse_collision(tr,n)!=None:
        n+=1
    return h,p,n,reverse_collision(tr,n-1)
def decode(tr,samples,known=None):
    """(signed initial time, direction) from list of (offset to tick, mask).
    Offsets j are zero-based, forward t+j, backward t-1-j in physical chronology.
    All nonempty observed ticks must be retained from the current cut.
    """
    samples=tuple(samples)
    h=len(samples);ts,labels=zip(*samples)
    gaps=tuple(b-a for a,b in zip(ts,ts[1:]))
    assert ts[0]>=0 and all(v>0 for v in gaps)
    ans=[]
    for lbl,x,dx,i,d in tr.families(h):
        for s in ([known]if known else [1,-1]):
            if labels[::s]!=lbl:continue
            sol=meet(x,dx,gaps[::s],(0,)*len(dx))
            if sol==None:continue
            j=i+sol[0]*d
            if d and not any(dx):raise ValueError('insufficient observations')
            idx=j if s==1 else j+h-1
            t=tr.event(idx)[0]+(0 if s==1 else 1)-s*ts[0]
            previous=tr.event(idx-s)[0]
            if (previous<t if s==1 else previous>=t):
                ans.append((t,s))
    if len(ans)!=1:raise ValueError(('zero or multiple candidates',ans))
    return ans[0]
def floor_block(t,d,v):
    assert t>=0
    from math import isqrt
    j=(isqrt((2*d-v)**2+8*v*t)-(2*d-v))//(2*v)
    assert j*d+v*j*(j-1)//2<=t<(j+1)*d+v*j*(j+1)//2
    return j
def state(t):
    s=1 if t>=0 else -1
    a=abs(t)
    if a<anchors[s]:p,z=induct.start(word,s)
    else:
        a-=anchors[s];p=3
        _,_,d,v,cert,(n,x,c)=bank[s]
        k=floor_block(a,d,v)
        a-=k*d+v*k*(k-1)//2
        z=n+k*cert['delta_L'],tuple(u+k*b for u,b in zip(x,cert['delta_x'])),c
    while a:
        dt,v,_=induct.tick(z,3,s)
        if dt>a:
            n,x,c=z
            z=(n,tuple((u-a)%n if j<3 else u for j,u in enumerate(x)),tuple(induct.S[u] if a%2 else u for u in c))
            break
        z=v;a-=dt
    n,x,c=z
    if s<0:
        x=tuple((-u-int(i<3))%n for i,u in enumerate(x))
        c=tuple((induct.V[1]if x[i] in (x[3:]if i<3 else x[:3])else induct.S)[v] for i,v in enumerate(c))
    return n,x,c
def samples_at(tr,t,s,h):
    lo=-1;hi=0
    while tr.event(lo)[0]>=t:lo*=2
    while tr.event(hi)[0]<t:hi=hi*2+1
    while hi-lo>1:
        m=(lo+hi)//2
        if tr.event(m)[0]<t:lo=m
        else:hi=m
    i=hi if s==1 else lo
    return [(s*(x-t)-int(s<0),l)for x,l in map(tr.event,range(i,i+s*h,s))]
def arr(z):
    n=len(z);x=[None]*6;c=[None]*6
    for j,(m,a,b)in enumerate(z):
        if a!=None:x[a]=j;c[a]=(m&1)+((m>>1)&2)
        if b!=None:x[b+3]=j;c[b+3]=((m>>1)&1)+((m>>2)&2)
    return n,tuple((u-x[3])%n for u in x),tuple(c)
def dense_events(y,s):
    bits=0
    for i,(m,a,b) in enumerate(y):
        mn,an,bn=y[(i+1)%len(y)]
        if a!=None and b!=None and m!=(12 if s>0 else 3):bits|=1<<(a*3+b)
        if s>0 and (m,mn)==(8,4):bits|=1<<(an*3+b)
        if s<0 and (m,mn)==(1,2):bits|=1<<(a*3+bn)
    return bits
def verify():
    tr=Trace(511)
    for s in (1,-1):
        z=dense.parse(word)
        i=0 if s==1 else -1
        for k in range(4096):
            if k<120 or k%17==0:
                assert state(s*k)==arr(z)
            y,z=dense.step(z,s)
            f=dense_events(y,s)
            t,l=tr.event(i)
            assert (not f and (t>k if s>0 else t<-1-k)) or (f==l and t==(k if s>0 else -1-k))
            if f:i+=s
    print('All 8192 direct transitions checked for complete named event masks.')
def rows(file,header,body):
    with open(file+'.csv','w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(body)
def main():
    verify()
    summary=[];examples=[];cal=[]
    for n in (1,2,3):
        for comb in combinations(range(9),n):
            b=sum(1<<i for i in comb);tr=Trace(b)
            h,(u,v),k,r=minimum(tr)
            ll,g=tr.word(u,h-1)
            summary.append([names(b),h,tr.event(u)[0],tr.event(v)[0],ll,g,k,''if not r else tr.event(r[0])[0],''if not r else tr.event(r[1]+k-2)[0]+1])
            for t in (-10**18,-10**6,-100,-1,0,1,100,10**6,10**18):
                for s in (1,-1):
                    w=samples_at(tr,t,s,k)
                    assert decode(tr,w[:h],s)==(t,s)
                    assert decode(tr,w)==(t,s)
                    if names(b)in ['01','02','22','01 10','01 10 22','02 10 21']:
                        examples.append([names(b),w,*decode(tr,w),*state(t)])
            if n==1:
                for lbl,x,dx,i,d in tr.families(h):
                    U=[tr.event(i+j*d)[0]for j in range(3)]
                    cal.append([names(b),i,d,x,dx,U[0],U[1]-U[0],U[2]-2*U[1]+U[0]])
    rows('thresholds','clocks h_known first_a first_b masks_h_minus_1 gaps_h_minus_1 h_unknown cut_plus cut_minus',summary)
    rows('single','pair i stride gaps dgaps first_t dt ddt',cal)
    rows('examples','clocks input time sign N positions colours',examples)
    print(len(summary),'sets tested,',len(examples),'examples saved')
if __name__=='__main__':main()
