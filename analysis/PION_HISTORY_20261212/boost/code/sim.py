"""Exclusive pi+pi- -> pi0pi0 -> 4gamma. Units MeV, c=1. Arrays [E,px,py,pz]."""
from pathlib import Path
import numpy as np
import itertools
PC=139.57039
PN=134.9768
P=344.
EPS=1.
ROOT=20261212
MODELS={'flat':0.,'P2':.8}
def rng(*keys):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([ROOT,*keys])))
def init(sign,eps=EPS):
    a=P+sign*eps;b=-P+sign*eps
    pin=np.array([[np.hypot(PC,a),0,0,a],[np.hypot(PC,b),0,0,b]])
    tot=pin.sum(axis=0)
    return pin,tot,np.sqrt(msq(tot)),tot[3]/tot[0]
def msq(k):
    return k[...,0]**2-(k[...,1:]**2).sum(axis=-1)
def bz(k,b):
    """Active Lorentz boost along z."""
    g=1/np.sqrt(1-b*b);w=k.copy()
    w[...,0]=g*(k[...,0]+b*k[...,3])
    w[...,3]=g*(k[...,3]+b*k[...,0])
    return w
def cm(k):
    """Passive boost to event rest frame using ONLY the four photon vectors."""
    p=k.sum(axis=1)
    v=p[:,None,1:]/p[:,None,0:1]
    g=1/np.sqrt(1-(v*v).sum(-1,keepdims=True))
    vp=(v*k[...,1:]).sum(-1,keepdims=True)
    e=k[...,0:1]
    return np.concatenate([g*(e-vp),k[...,1:]+(g*g/(1+g)*vp-g*e)*v],axis=-1)
def unit(gen,n,a=0.):
    if a==0:
        z=gen.uniform(-1,1,n)
    else:
        z=np.empty(n);idx=np.arange(n)
        while len(idx):
            c=gen.uniform(-1,1,len(idx))
            good=gen.uniform(0,1+a,len(idx))<1+a*(3*c*c-1)*.5
            z[idx[good]]=c[good]
            idx=idx[~good]
    phi=gen.uniform(0,2*np.pi,n);s=np.sqrt(1-z*z)
    return np.stack([s*np.cos(phi),s*np.sin(phi),z],axis=-1)
def geometry(gen,n,a):
    axis=unit(gen,n,a)
    d=unit(gen,n*2).reshape(n,2,3)
    perm=gen.random((n,4)).argsort(axis=1)
    return axis,d,perm
def parents(axis,sign):
    _,_,W,b=init(sign)
    q=np.sqrt(W*W/4-PN**2)
    dirs=np.stack([axis,-axis],axis=1)
    return np.concatenate([np.full((*dirs.shape[:-1],1),W/2),q*dirs],axis=2),b
def decay(p,d):
    # Exact canonical boost from rest axes into the frame of parent p.
    # For k=(m/2)(1,d), E'=(E_parent + p.d)/2 and k'=(p+d*m+p*(p.d)/(E+m))/2.
    e=p[...,:1];u=p[...,1:];dot=(d*u).sum(-1,keepdims=True)
    s=np.concatenate([dot,PN*d+u*dot/(e+PN)],axis=-1)
    return np.stack([.5*(p+s),.5*(p-s)],axis=2).reshape(len(p),4,4)
def shuffle(k,perm):
    return np.take_along_axis(k,perm[:,:,None],axis=1)
def paired(g,sign):
    axis,d,perm=g
    p,b=parents(axis,sign)
    return shuffle(bz(decay(p,d),b),perm)
def independent(g,sign):
    # In this sample the decay is generated directly in the laboratory
    # via each parent's LAB four-momentum. No copied rest-frame event.
    axis,d,perm=g
    p,b=parents(axis,sign)
    return shuffle(decay(bz(p,b),d),perm)
def accept(k):
    return ((k[...,0]>30)&(np.abs(k[...,3])<.9*k[...,0])).all(axis=1)
def check(k,sign,perm):
    _,p,W,b=init(sign)
    unshuffled=shuffle(k,perm.argsort(axis=1))
    moms=unshuffled.reshape(len(k),2,2,4).sum(axis=2)
    residuals={
        'four_momentum_MeV':abs(k.sum(axis=1)-p).max(),
        'photon_mass2_MeV2':abs(msq(k)).max(),
        'pi0_mass_MeV':abs(np.sqrt(msq(moms))-PN).max(),
        'CM_total_MeV':abs(cm(k).sum(axis=1)-np.array([W,0,0,0])).max(),
        'lab_correct':int((np.sign(k[...,3].sum(axis=1))==sign).sum())}
    assert min(k[...,0].ravel())>0 and residuals['lab_correct']==len(k)
    assert max(v for key,v in residuals.items() if key!='lab_correct')<1e-8
    return residuals
labels=['E'+str(i) for i in range(1,5)]+['n'+str(i)+d for i in range(1,5) for d in 'xyz']
pairs=list(itertools.combinations(range(4),2))
labels+=[what+str(i+1)+str(j+1) for what in ('cos','mass') for i,j in pairs]+['triple123','zprod1234']
def features(k):
    v=shuffle(k,(-k[...,0]).argsort(axis=1))
    e=v[...,0];n=v[...,1:]/e[:,:,None]
    C=np.column_stack([(n[:,i]*n[:,j]).sum(axis=1) for i,j in pairs])
    M=np.column_stack([np.sqrt(np.maximum(0.,msq(v[:,i]+v[:,j]))) for i,j in pairs])
    T=(np.cross(n[:,0],n[:,1])*n[:,2]).sum(axis=1)
    Z=n[:,:,2].prod(axis=1)
    return np.column_stack([e.round(7),n.reshape(len(n),12).round(9),C.round(9),M.round(7),T.round(9),Z.round(9)])

