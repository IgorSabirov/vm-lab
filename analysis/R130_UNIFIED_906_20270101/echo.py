"""Inversion check in physical coordinates, adapted from ProbeHybrid906.
No recorded command sequence is played backwards. All ring operators come from kernel.
"""
import cmath, math
from collections import defaultdict
from .kernel import Engine, canonical, colour, WORDS
from . import crystal
import numpy as np
def find(array,x,v):
    for k,(a,b) in enumerate(array):
        if np.max(abs(x-a))<1e-9 and np.max(abs(v-b))<1e-9:return k
    array.append((x,v))
    return len(array)-1
def step(H,z,mech,mode,s,rate):
    new={};m2=[];f2=[];cache={};bins=defaultdict(list);fcache={}
    def update(idx,on):
        if (idx,on) not in cache:
            x,v=mech[idx]
            if s>0:x,v,_=crystal.move(x,v,s,rate)
            v,d=crystal.reflect(x,v,on)
            if s<0:x,v,_=crystal.move(x,v,s,rate)
            cache[idx,on]=(find(m2,x,v),on and d*s>0)
        return cache[idx,on]
    def contact(b,i):
        j,on=crystal.active(b)
        a,swap=update(i,on)
        return (crystal.exchange(b,j) if swap else b),a
    for (n,b,w,i,f),ampl in z.items():
        n0=len(n)
        if s<0:b,i=contact(b,i)
        else:(n,b,w),_=H.structure(n,b,w,1)
        for y,c in colour(b,'minus',s):
            if s>0:
                y,k=contact(y,i)
                u=canonical(n,y,w)
            else:
                k=i
                u=canonical(*H.structure(n,y,w,-1)[0])
            force=s*(len(u[0])-n0)*.5
            a=mode[f]*cmath.exp(-1j*s);d=force*(cmath.exp(-1j*s)-1)
            angle=(s-math.sin(s))*force**2+(d*a.conjugate()).imag
            a+=d
            g=fcache.get((f,force))
            if g is None:
                x,y=math.floor(a.real/1.e-11),math.floor(a.imag/1.e-11)
                g=min((j for r in (x-1,x,x+1) for t in (y-1,y,y+1) for j in bins.get((r,t),[]) if abs(f2[j]-a)<1.e-11),default=len(f2))
                if g==len(f2):bins[x,y].append(g);f2.append(a)
                fcache[f,force]=g
            key=(*u,k,g)
            new[key]=new.get(key,0j)+c*ampl*cmath.exp(1j*angle)
    dead=sum(abs(a) for a in new.values() if abs(a)<2e-13)
    return {k:a for k,a in new.items() if abs(a)>=2e-13},m2,f2,dead

def test(g,x,s,r,N):
 H=Engine(g);ini=H.init(0,x)
 a,v=crystal.sim.init(202612303,1,True)
 m=[(a,v)];f=[0j];err=peak=0;z={(*ini,0,0):1}
 for d in [s]*N+[-s]*N:
  z,m,f,de=step(H,z,m,f,d,r)
  peak=max(peak,len(z));err+=de
 assert len(z)==1
 (n,b,w,i,j),am=next(iter(z.items()))
 assert (n,b,w)==ini
 res=dict(dx=np.max(abs(m[i][0]-a)),dv=np.max(abs(m[i][1]-v)),field=abs(f[j]),amplitude=abs(am-1),discarded_l1=err)
 assert max(res.values())<1.e-9
 H.names_move.cache_clear()
 return dict(top=g,low=x,sign=s,rate=r,N=N,peak=peak,**res)

def execute(item):
    return test(*item)
