"""Exact coherent-state path evolution of an additional one-mode model.
Use cos/sin phases in binary64. No Fock cutoff here. Discrete time.
"""
import math,cmath,sys,csv
from collections import defaultdict
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import entr
import law
@lru_cache(None)
def measure(z):
    # Structural change in I, including the cyclic seam. Independent of L.
    m=[b for _,b in z]
    D=sum(x in (3,12) for x in m)-sum((a,b) in ((1,2),(8,4)) for a,b in zip(m,m[1:]+m[:1]))
    C=sum(bool(x&4)+bool(x&8) for x in m)
    return np.array([len(m),C,D],float)
def osc(a,f,s):
    rot=cmath.exp(-1j*s)
    b=f*(rot-1)
    return rot*a+b, f*f*(s-math.sin(s))+(b*(rot*a).conjugate()).imag
def run(name,gate,g,s,end,snap=None):
    measure.cache_clear()
    r=law.Ring(name)
    states={r.start:[(1+0j,0j,0.)]}
    prev=0
    for k in range(end+1):
        M=np.zeros(3)
        n=tot=0.;a=Z=0j;gmat=[];probs={};pn={};p0={}
        for x,ls in states.items():
            A=np.array([b for b,c,d in ls]);q=np.array([c for b,c,d in ls]);th=np.array([d for b,c,d in ls])
            # Removing all bath phases retains the exact overlap magnitudes.
            can=A*np.exp(1j*th);D=q[:,None]-q[None,:]
            K=np.exp(-.5*np.abs(D)**2)
            amp=K*np.exp(1j*np.imag(q.conj()[:,None]*q[None,:]))*can.conj()[:,None]*can[None,:]
            p=amp.sum().real
            probs[x]=p;pn[x]=np.vdot(A,K@A).real;p0[x]=abs(A.sum())**2
            f=measure(x)
            M+=f*p;tot+=p
            b=amp.sum(axis=0)@q
            a+=b;Z+=g*f[2]*b;n+=np.vdot(q,amp@q).real
            gmat.append((q,can))
        assert max(abs(tot-1),abs(sum(pn.values())-1),abs(sum(p0.values())-1))<1e-10
        # Spectrum via projection of the coherent expansion with a posterior trace check
        lim=72
        while True:
            B=np.empty((lim,len(states)),complex)
            for j,(q,c) in enumerate(gmat):
                v=c*np.exp(-abs(q)**2/2)
                for i in range(lim):
                    B[i,j]=v.sum();v*=q/math.sqrt(i+1)
            if abs(np.vdot(B,B).real-1)<1e-12:break
            lim+=40
        ev=np.clip(np.linalg.eigvalsh(B@B.conj().T)[::-1],0,1)
        ep=ev@np.arange(len(ev))
        N=(np.abs(B)**2).sum(axis=1)@np.arange(lim)
        assert abs(N-n)<1e-9
        if snap is not None:snap.append(dict(probs=probs,pn=pn,p0=p0,n=n,M=M.copy(),a=a,Z=Z))
        meanN=sum(p0[x]*len(x) for x in states)
        c=Z-g*M[2]*a
        yield dict(seed=name,gate=gate,g=g,t=k*s,histories=sum(len(t)for t in states.values()),masks=len(states),
            length=M[0],Ecol=M[1],D=M[2],n=n,dn=n-prev,nfl=n-abs(a)**2,passive=ep,erg=n-ep,
            Sfield=entr(ev).sum()/np.log(2),ReC=c.real,ImC=c.imag,Jstart=-2*Z.imag,alpha_re=a.real,alpha_im=a.imag,
            TVbare=sum(abs(probs[x]-p0[x])for x in states)/2,TVclassical=sum(abs(probs[x]-pn[x])for x in states)/2,
            dlength=M[0]-meanN,dEcol=M[1]-sum(p0[x]*measure(x)[1]for x in states),
            cutoff=lim,traceerr=abs(1-sum(ev)))
        prev=n
        if k==end:break
        nxt=defaultdict(list)
        for x,ls in states.items():
            for y,b in r.edges(x,gate,s):
                z=x if s==1 else y
                assert measure(z)[2]==len(r.geom(z))-len(z)
                f=g*measure(z)[2]
                for amp,al,ph in ls:
                    a1,p1=osc(al,f,s)
                    nxt[y].append((amp*complex(*b)/r.D,a1,ph+p1))
        states=nxt
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    law.check_local()
    tab=None
    with open(out/'trajectory.csv','w') as fp:
        for z,n in [('F',16),('84',16),('C',15),('906',10)]:
            for gate in ['G','joint']:
                for g in ([.5]if gate=='G'else [0.,.25,.5,1.]):
                    for s in [1,-1]:
                        t=list(run(z,gate,g,s,n))
                        if tab is None:tab=csv.DictWriter(fp,fieldnames=list(t[0]));tab.writeheader()
                        tab.writerows(t);fp.flush()
                        if gate=='G' or g==0:assert max(e['TVbare'] for e in t)<1e-11
                        if gate=='joint' and g==.5:
                            for key in ['TVbare','TVclassical','dlength','dEcol']:
                                a=next(((e['t'],e[key]) for e in t if abs(e[key])>1e-10),None)
                                print(z,s,key,a)
