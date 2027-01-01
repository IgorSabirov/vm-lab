"""Conditional event generator. Rows [E, px, py, pz], c=1. No acceptance cuts."""
import numpy as np
from itertools import combinations
M0=134.9768
alpha=np.pi/12
def rng(*idx):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([34412026,*idx])))
def inv(f,u,l,h):
    a=np.full(len(u),l,dtype=float);b=np.full(len(u),h,dtype=float)
    for _ in range(54):
        mid=(a+b)*.5
        cond=f(mid)<u
        a=np.where(cond,mid,a);b=np.where(cond,b,mid)
    ans=(a+b)*.5
    assert np.max(abs(f(ans)-u))<5e-14
    return ans
def axes(R,n,mode):
    """Integrate over azimuth analytically, then invert the two CDFs."""
    r=R.random(n)
    if mode=='phasepi':
        # The difference amplitude is proportional to z*x.
        z=inv(lambda z:.5+(z**3/3-z**5/5)*(15/4),r,-1,1)
        phi=inv(lambda phi:(phi+.5*np.sin(2*phi))/(2*np.pi),R.random(n),0,2*np.pi)
    else:
        d=0. if mode=='iso' else .2
        a=alpha if mode=='phase0' else 0.
        # Amplitude = A(z) + B(z) cos²(phi)
        A=np.array([1-d/2,1.5*d*np.cos(a)**2])
        B=1.5*d*np.sin(a)**2*np.array([1.,-1.])
        c0,c2,c4=np.convolve(A,A)+np.convolve(A,B)+3/8*np.convolve(B,B)
        cum=lambda z:z*(c0+(z*z)*(c2/3+(z*z)*c4/5))
        z=inv(lambda z:.5+.5*cum(z)/cum(1.),r,-1,1)
        if mode=='phase0':
            aa=A[0]+A[1]*z*z;bb=B[0]+B[1]*z*z
            z0=aa**2+aa*bb+3*bb**2/8
            z2=aa*bb+bb**2/2;z4=bb**2/8
            phi=inv(lambda x:(x+.5*(z2/z0)*np.sin(2*x)+.25*(z4/z0)*np.sin(4*x))/(2*np.pi),R.random(n),0,2*np.pi)
        else:phi=R.uniform(0,2*np.pi,n)
    s=np.sqrt(1-z*z)
    return np.column_stack([s*np.cos(phi),s*np.sin(phi),z])
def produce(R,n,mode,pin):
    assert np.allclose(pin[:,1:].sum(0),0,atol=1e-12)
    W=pin[:,0].sum()
    e=W/2;q=np.sqrt((e-M0)*(e+M0))
    u=axes(R,n,mode)
    # Strict runs use actual numerical momenta from the history integrator.
    if mode in ('iso','SD'):
        z=pin[0,1:]/np.linalg.norm(pin[0,1:])
        y=np.array([0.,1.,0.])
        u=u@np.stack([np.cross(y,z),y,z])
    pv=q*np.stack([u,-u],axis=1)
    # Full phase space, independent isotropic two-body decay in each rest frame.
    a=R.normal(size=(n,2,3))
    a/=np.linalg.norm(a,axis=2,keepdims=True)
    t=(a*pv).sum(-1,keepdims=True)
    v=M0*a+t*pv/(e+M0)
    k=np.empty((n,2,2,4))
    k[:,:,0,:]=.5*np.concatenate([e+t,pv+v],axis=2)
    k[:,:,1,:]=.5*np.concatenate([e-t,pv-v],axis=2)
    perm=R.random((n,4)).argsort(axis=1)
    return np.take_along_axis(k.reshape(n,4,4),perm[:,:,None],axis=1),u
def msq(x):
    return x[...,0]**2-np.sum(x[...,1:]**2,axis=-1)
def reconstruct(k):
    # Reconstruct the parent direction with no generator labels.
    k=np.take_along_axis(k,(-k[...,0]).argsort(axis=1)[:,:,None],axis=1)
    pair=np.stack([k[:,0]+k[:,i] for i in [1,2,3]],axis=1)
    other=np.stack([k[:,i]+k[:,j] for i,j in [(2,3),(1,3),(1,2)]],axis=1)
    err=np.stack([np.sqrt(np.maximum(0,msq(p)))-M0 for p in (pair,other)],axis=-1)
    score=(err**2).sum(axis=2)
    sel=np.argmin(score,axis=1)
    idx=np.arange(len(k))
    p=pair[idx,sel,1:]
    return k,p/np.linalg.norm(p,axis=1,keepdims=True),err[idx,sel],np.sort(score,axis=1)[:,1]
pairs=list(combinations(range(4),2))
labels=['E'+str(i) for i in range(1,5)]+['n'+str(i)+d for i in range(1,5) for d in 'xyz']
labels+=[m+str(i+1)+str(j+1) for m in ['cos','mass'] for i,j in pairs]+['triple123','zprod1234','ux2','uy2','uz2']
def features(k,u):
    e=k[...,0];n=k[...,1:]/e[:,:,None]
    C=np.column_stack([(n[:,i]*n[:,j]).sum(1) for i,j in pairs])
    mass=np.column_stack([np.sqrt(np.maximum(0.,msq(k[:,i]+k[:,j]))) for i,j in pairs])
    T=(np.cross(n[:,0],n[:,1])*n[:,2]).sum(1)
    V=n[:,:,2].prod(1)
    return np.column_stack([e.round(7),n.reshape(len(k),12).round(9),C.round(9),mass.round(7),T.round(9),V.round(9),(u*u).round(9)])

