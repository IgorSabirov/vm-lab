"""Propagate the full state across complete contact blocks, both signs of time.
No field measurements, no normalizations. Fock exponentials computed as matrices.
"""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import csv,sys,math
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.linalg import expm
from scipy.special import entr
from collections import defaultdict
import law
from readprofile import O
if __name__=='__main__':dest=Path(sys.argv[1])
def dist(x,y):return sum(abs(x.get(i,0)-y.get(i,0))for i in x.keys()|y.keys())/2
def l2(a,b):return math.sqrt(sum(np.linalg.norm(a.get(z,0)-b.get(z,0))**2 for z in a.keys()|b.keys()))
def aggregate(p,f):
    q=defaultdict(float)
    for z,a in p.items():q[f(z)]+=a
    return dict(q)
@lru_cache(None)
def D(z):
    w=[m for i,m in z]
    return sum(x in(3,12)for x in w)-sum(v in ((1,2),(8,4))for v in zip(w,w[1:]+w[:1]))
@lru_cache(None)
def prof(z):return O(tuple(m for i,m in z))
def named(z):return ''.join(format(m,'X') for i,m in z)
def cyc(z):
    w=named(z);return min(w[i:]+w[:i] for i in range(len(w)))
class System:
    def __init__(self,seed,L,g):
        self.r=law.Ring(seed);self.seed=seed;self.g=g;self.L=L;self.n=np.arange(L)
        a=np.diag(np.sqrt(self.n[1:]),1)
        self.X=a+a.T;self.vac=np.eye(L,dtype=complex)[0]
        self.M={};self.U={}
    def init(self):return {self.r.start:self.vac}
    def B(self,d,h):
        if (d,h)not in self.M:
            self.M[d,h]=expm((-1j*h)*(np.diag(self.n)+self.g*d*self.X))
        return self.M[d,h]
    def Bstep(self,z,h):
        if h==0:return z
        return {x:self.B(D(x),h)@v for x,v in z.items()}
    def edges(self,x,s):
        if (x,s)not in self.U:
            z={y:complex(*b)/self.r.D for y,b in self.r.edges(x,'joint',s)}
            assert all(D(y)==len(self.r.geom(y))-len(y) for y in z)
            self.U[x,s]=z
        return self.U[x,s]
    def move(self,z,s,kind='bare'):
        out={}
        for x,v in z.items():
            for y,k in self.edges(x,s).items():
                q=v if kind=='bare'else self.B((D(y)+D(x))/2,s)@v
                out[y]=out.get(y,0)+k*q
        return out
    def block(self,z,s):
        # Hbar = I N + g [ D + Udag D U ] X / 2.  Vbar=U exp(-i Hbar).
        out={};done=set()
        for t in z:
            if t in done:continue
            row=sorted(self.edges(t,s))
            col=sorted(self.edges(row[0],-s))
            assert t in col and len(col)==len(row)
            done.update(col)
            W=np.array([[self.edges(x,s)[y]for x in col] for y in row])
            assert np.linalg.norm(W.conj().T@W-np.eye(len(col)))<1e-13
            A=(np.diag([D(x)for x in col])+W.conj().T@np.diag([D(y)for y in row])@W)/2
            e,P=np.linalg.eigh(A)
            v=P.conj().T@np.stack([z[x]if x in z else np.zeros(self.L)for x in col])
            for j,d in enumerate(e):v[j]=self.B(float(d),s)@v[j]
            y=W@P@v
            for x,b in zip(row,y):
                assert x not in out
                out[x]=b
        return out
    def step(self,z,s,kind):
        if kind=='operator':return self.block(z,s)
        if kind in ['bare','edge']:return self.move(z,s,kind)
        q=float(kind);p=1-q
        h1,h2=(p,q) if s==1 else (-q,-p)
        return self.Bstep(self.move(self.Bstep(z,h1),s),h2)
def obs(z):
    v=np.stack(list(z.values()))
    p=dict(zip(z,np.sum(abs(v)**2,axis=1)))
    h=np.linalg.eigvalsh(v.T@v.conj())
    return p,dict(norm=sum(p.values()),n=(np.sum(abs(v)**2,axis=0)@np.arange(v.shape[1])),S=(entr(np.maximum(0,h)).sum()/np.log(2) if abs(sum(p.values())-1)<2e-10 else None),ell=sum(len(x)*a for x,a in p.items()))
def series(sys,s,T,kinds,write):
    z={k:sys.init()for k in kinds};orig='0'
    for j in range(1,T+1):
        for k in kinds:z[k]=sys.step(z[k],s,k)
        p={};q={}
        for k in kinds:p[k],q[k]=obs(z[k])
        for k in kinds:
            t=s*j;S=p[k];bare=p['bare']
            v=q[k]
            tc=aggregate(S,cyc);bc=aggregate(bare,cyc)
            r=dict(seed=sys.seed,g=sys.g,L=sys.L,kind=k,t=t,**v,dL=v['ell']-q['bare']['ell'],TVbare=dist(S,bare),TVorig=dist(S,p[orig]),TVprofile=dist(aggregate(S,prof),aggregate(bare,prof)),TVlength=dist(aggregate(S,len),aggregate(bare,len)),P0B7=tc.get('0B7',0),P096=tc.get('096',0),dp=tc.get('0B7',0)-bc.get('0B7',0),dp096=tc.get('096',0)-bc.get('096',0),closure=None)
            if k not in ('bare','edge','operator') and D(sys.r.start)==0:
                r['closure']=l2(z[k],sys.Bstep(z[orig],float(k)))
                assert r['closure']<1e-10 and r['TVorig']<1e-11
            if k!='edge':assert abs(v['norm']-1)<1e-10
            write('full',r)
            if sys.seed=='906'and sys.g==.5 and sys.L==64 and abs(t)>=9:
                for x in S:
                    write('named',dict(t=t,kind=k,ids=' '.join(str(m)for m,_ in x),word=named(x),prob=S[x],delta=S[x]-bare.get(x,0)))
    for k in kinds:
        state=z[k];lost=0
        for j in range(T):
            state=sys.step(state,-s,k)
            lost+=sum(np.linalg.norm(x)for x in state.values()if np.linalg.norm(x)<1e-13)
            state={x:a for x,a in state.items()if np.linalg.norm(a)>=1e-13}
        val=l2(state,sys.init())
        if k!='edge':assert val+lost<1e-10
        write('echo',dict(seed=sys.seed,g=sys.g,L=sys.L,kind=k,t=s*T,error=val,discarded=lost))
def certificate(write,L):
    system=System('F',L,.5)
    inputs=sorted(system.edges(system.r.start,1))
    x,y=sorted(system.edges(inputs[0],-1))
    for k in ('0','0.5','1','edge','operator'):
        a,b=[system.step({i:system.vac},1,k)for i in (x,y)]
        scalar=sum(np.vdot(a[z],b[z]) for z in a)
        write('gram',dict(L=L,kind=k,x=named(x),y=named(y),D1=D(x),D2=D(y),re=scalar.real,im=scalar.imag,absolute=abs(scalar),norm_plus=1+scalar.real,norm_plusi=1-scalar.imag))
if __name__=='__main__':
    law.check_local();handles={};tabs={}
    def write(file,v):
        if file not in tabs:
            handles[file]=(dest/(file+'.csv')).open('w')
            tabs[file]=csv.DictWriter(handles[file],fieldnames=v.keys())
            tabs[file].writeheader()
        tabs[file].writerow(v)
    for L in [16,32,64]:
        certificate(write,L)
        for g in ([.5] if L!=64 else [.25,.5,.75,1.]):
            for seed in (['906','84','F','C','3','096']if g==.5 and L==64 else ['906']):
                kinds=['bare','0','0.25','0.5','0.75','1','edge','operator']
                sys0=System(seed,L,g)
                for s in (1,-1):series(sys0,s,10,kinds,write)
                for fp in handles.values():fp.flush()
                print(seed,L,g,'done',flush=True)
    for fp in handles.values():fp.close()
