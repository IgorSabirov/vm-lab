"""Reversible tagged two-row ring + mechanical basis + untruncated oscillator.
The amplitude and its coherent-state label are separated until the final Gram sum.
All finite-step coefficients of the colour paths are exactly dyadic here."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
import cmath,math,csv,itertools,sys
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import rings,law,color24,crystal
from arrighi_open_escape import WORDS
ROOT=Path(__file__).resolve().parents[1]
def canonical(n,b,w):
    j=n.index(min(n))
    if not j:return n,b,w
    return n[j:]+n[:j],b[j:]+b[:j],w[j:]+w[:j]
AA=5|16|64
BB=10|32
class Space(law.Ring):
    def __init__(self,word):
        super().__init__(word)
        self.names_move=lru_cache(16384)(self.names_move)
    def names_move(self,n):
        return tuple(self.join(self.half(a,1),self.half(b,0)) for a,b in zip(n,n[1:]+n[:1]))
    def init(self,cut,lower):
        b=bytearray((v|((16*bool(v&5)+32*bool(v&10)) if (i-cut)%len(self.start)<4 else 0)) for i,(_,v) in enumerate(self.start))
        b[next(i for i,x in enumerate(b) if x&5)]|=64
        return tuple(range(len(b))),bytes(b),bytes(rings.read(lower.ljust(len(b),'0')))
    def transport(self,n,b,w,s):
        a,c=(BB,AA) if s>0 else (AA,BB)
        return self.names_move(n),bytes((x&a)|(y&c) for x,y in zip(b,b[1:]+b[:1])),bytes((x&a)|(y&c) for x,y in zip(w,w[1:]+w[:1]))
    def rewrite(self,n,b,w,s):
        # simultaneous vacuum-supported involution, counts at its input
        p=[-1 if k else m&15 for m,k in zip(b,w)]
        nn=[];bb=bytearray();ww=bytearray()
        split=merge=hit=cross=col13=col31=0
        delay,hidden=(12,(8,4)) if s>0 else (3,(1,2))
        for i,(u,x,y) in enumerate(zip(n,b,w)):
            j=(i+1)%len(b);z=p[i];pair=z,p[j]
            if x&5 and x&10 and z!=delay:
                cross+=1
                col13+=int(x&15==11);col31+=int(x&15==7)
            if z in (3,12):
                split+=1;hit+=bool(x&48)
                nn.extend((self.half(u,0),self.half(u,1)))
                bb.extend((x&AA,x&BB) if z==3 else (x&BB,x&AA))
                ww.extend((0,0))
            elif pair in ((1,2),(8,4)):
                merge+=1;cross+=int(pair==hidden);hit+=bool((x|b[j])&48)
                nn.append(self.join(u,n[j]));bb.append(x|b[j]);ww.append(0)
            elif (p[i-1],z) not in ((1,2),(8,4)):
                nn.append(u);bb.append(x);ww.append(y)
        assert len(nn)-len(n)==split-merge
        return (tuple(nn),bytes(bb),bytes(ww)),(int(hit>0),split,merge,cross,col13,col31)

@lru_cache(None)
def rule(x,kind,s):
    return tuple((y|(x&64),complex(*a)/color24.scale(x&63,kind,s))
                 for y,a in color24.rule(x&63,kind,s))
def colour(b,kind,s):
    q=bytearray(len(b));ids=[];options=[]
    for j,m in enumerate(b):
        r=rule(m,kind,s)
        if len(r)==1:
            q[j],a=r[0];assert a==1
        else:ids.append(j);options.append(r)
    for v in itertools.product(*options):
        a=1
        for j,(m,z) in zip(ids,v):q[j]=m;a*=z
        yield bytes(q),a

@lru_cache(65536)
def osc(s,ds):
    if not ds:return 0j,0.
    q,h=osc(s,ds[:-1]);r=cmath.exp(-1j*s);f=ds[-1]*.5
    beta=(r-1)*f
    return r*q+beta,h+(s-math.sin(s))*f*f+(beta*(r*q).conjugate()).imag
@lru_cache(65536)
def overlap(s,d,e):
    a,x=osc(s,d);b,y=osc(s,e)
    return cmath.exp(-abs(a-b)**2/2+1j*(y-x+(a.conjugate()*b).imag))
def probability(s,branches):
    r=abs(sum(branches.values()))**2
    if len(branches)==1:return r,r
    p=sum(abs(z)**2 for z in branches.values())
    for (d,a),(e,b) in itertools.combinations(branches.items(),2):
        p+=2*(a.conjugate()*b*overlap(s,d,e)).real
    assert p>=-1e-12
    return r,p
@lru_cache(65536)
def inv(w):
    m,c,r=rings.charge(w)
    return m,c-r,r
def forward_structure(H,n,b,w):
    (n,b,w),event=H.rewrite(n,b,bytes(rings.D(w,1)),1)
    return H.transport(n,b,w,1),event
def reverse_structure(H,n,b,w):
    (n,b,w),event=H.rewrite(*H.transport(n,b,w,-1),-1)
    return (n,b,bytes(rings.D(w,-1))),event

def propagate(H,start,s,kind,rate,N=9,audit=False):
    # a path of active W values is used solely to share an LJ calculation
    states={(*start,()):{():1+0j}}
    m,h,r0=inv(start[2])
    last=[len(start[0])]*2
    for k in range(1,N+1):
        nxt={};evs={}
        vals=[[0.]*(14 if audit else 10) for _ in range(2)]
        def accumulate(event,branches,u,r,hist):
            for v,p in zip(vals,probability(s,branches)):
                v[0]+=p
                for l,quantity in enumerate(event[:6],1):v[l]+=p*quantity
                for l,quantity in enumerate(event[6:],10):v[l]+=p*quantity
                v[7]+=p*u;v[8]+=p*r;v[9]+=p*sum(hist)
        for (n,b,w,hist),amps in states.items():
            if s>0:
                (n1,b1,w1),event=forward_structure(H,n,b,w)
                accumulate(event,amps,len(b1),inv(w1)[2],hist)
            else:
                if rate:b,hist=crystal.gate(b,s,hist,rate)
                n1,b1,w1=n,b,w
            for y,c in colour(b1,kind,s):
                mh=hist
                if s>0:
                    if rate:y,mh=crystal.gate(y,s,hist,rate)
                    key=(*canonical(n1,y,w1),mh)
                else:
                    z,event=reverse_structure(H,n1,y,w1)
                    key=(*canonical(*z),mh)
                    assert evs.setdefault(key,event)==event
                d=s*(event[1]-event[2])
                assert inv(key[2])[:2]==(m,h)
                target=nxt.setdefault(key,{})
                for ds,a in amps.items():
                    t=ds+(d,)
                    target[t]=target.get(t,0j)+a*c
        states={key:{d:a for d,a in aa.items() if a} for key,aa in nxt.items() if any(aa.values())}
        if s<0:
            for key,aa in states.items():
                accumulate(evs[key],aa,len(key[0]),inv(key[2])[2],key[3])
        else:
            assert abs(sum(abs(sum(a.values()))**2 for a in states.values())-1)<1e-10
            if k==N:
                assert abs(sum(probability(s,a)[1] for a in states.values())-1)<1e-10
        for mode,v in enumerate(vals):
            assert abs(v[0]-1)<1e-10 and abs(v[7]-last[mode]-v[2]+v[3])<1e-10
            last[mode]=v[7]
            yield (k-1,mode,len(states),*v)
def job(args):
    label,s,cut,lower,rate=args
    H=Space(WORDS[label]);initial=H.init(cut,lower)
    data=[]
    for kind in ['S','G','minus']:
        for row in propagate(H,initial,s,kind,rate):
            if kind=='minus' or not row[1]:data.append((*args,kind,*row))
    return data
header='word sign cut lower rate law j mode n_basis norm trigger splits merges ticks c13 c31 u_after radiation reflections_at_probe'.split()
def save(path,cols,rows):
    with open(ROOT/'results'/path,'w',newline='') as f:
        a=csv.writer(f,lineterminator='\n');a.writerow(cols);a.writerows(rows)
def run():
    tt=list(itertools.product('AB',(1,-1),range(24),('000','328','B20'),(0,1024)))
    if 'fine' in sys.argv:tt=[(*x[:-1],2048) for x in tt if x[-1]]
    with ProcessPoolExecutor(int(os.environ.get("JOBS","4"))) as pool:
        rows=[]
        for j,out in enumerate(pool.map(job,tt),1):
            rows.extend(out)
            if j%48==0:print(j,len(tt),flush=True)
    save('coarse_and_fine_check.csv' if 'fine' in sys.argv else 'unified.csv',header,rows)
if __name__=='__main__':run()
