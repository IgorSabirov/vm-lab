"""Numerical check of a force snapshot independent of the time solver."""
from run import *
import hashlib, json
from itertools import product
assert hashlib.sha256((root/'inputs/writesym.npz').read_bytes()).hexdigest()=='6b9fefe04c95069077e57b36a64687bf6e7d0222873001bf0fa0d7987131e64e'
test=C.CDLL(str(root/'src/check.so'))
test.init(8)
test.snapshot.argtypes=[i,ip,p,p,p,p]
ix,r=setup()
n=len(ix); xyz=r[:3].T.copy(); w=r[3]; G=6.67430e-11
# Superpose a gentle deterministic distortion on a loaded upper surface.
rng=np.random.default_rng(43656)
z=np.load(root/'inputs/writesym.npz')
U=z['x0'].reshape(3,M).T.copy()
A=rng.normal(size=U.shape)*4e-6
port=np.arange(7)*4096
A[port,1]=np.linspace(-8e-5,8e-5,7)
q=np.linspace(-.71,.69,7)
out=np.zeros((2,3*M+7))
test.snapshot(n,ix,r,np.r_[A.T.ravel(),U.T.ravel(),np.zeros(3*M)],q,out)
# Reassemble spring matrix from the six positive bond directions.
coords=np.argwhere(np.indices((64,64,32)).sum(axis=0)%2==0)
ids=np.full((64,64,32),-1)
ids[tuple(coords.T)]=np.arange(M)
def stiffness(x):
    F=np.zeros_like(x); pairs=0; ratio=0
    for vec in [(1,1,0),(1,-1,0),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1)]:
        to=coords+vec; a=np.flatnonzero(to[:,2]<32)
        to[:,:2]%=64;b=ids[tuple(to[a].T)]
        pairs+=len(a);d=x[b]-x[a];ratio=max(ratio, np.linalg.norm(d,axis=1).max()/(np.sqrt(2)*.025))
        f=(d@vec)[:,None]*vec*.06/(.5661983847500274*.24/(2*np.pi))**2
        F[a]+=f;F[b]-=f
    assert pairs==385024
    return F,ratio
lib.spring.argtypes=[p,p]
F,ratio=stiffness(A)
tmp=np.empty((3,M))
lib.spring(tmp,A.T.copy())
errK=np.max(abs(F-tmp.T))/np.max(abs(F))
assert errK<1.e-13
F0,_=stiffness(U)
E=.06*np.sum(z['v0']**2)-.5*np.sum(U*F0)
assert abs(E/6.891559574057045e-8-1)<1e-12
assert np.max(abs(F0[port,1]))<1e-16
# Probe ports, edges, region around written pulse, and random nodes.
select=np.unique(np.r_[port,ids[0,2,0],ids[0,62,0],np.arange(0,128,16),ids[44,32,0],ids[44,0,0],ids[0,32,0],rng.integers(M,size=24)])
b=np.tile([0.,.027,-.025],7);mm=np.tile([.13,.0086,.019],7)
mpos=np.array([np.repeat((np.arange(7)*4-12)*.025,3),
    np.repeat(A[port,1],3)+b*np.sin(np.repeat(q,3)),-.1-b*np.cos(np.repeat(q,3))]).T
def self_terms(d,v):
    # Taylor expansion of (d+v)/|d+v|^3 via scalar binomial.
    r2=(d*d).sum(axis=1,keepdims=True)
    r2[r2==0]=np.inf
    a=(d*v).sum(axis=1,keepdims=True)/r2
    b=(v*v).sum(axis=1,keepdims=True)/r2
    expansion=v*(1-3*a)+d*(-3*a-1.5*b+7.5*a*a)
    exact=(d+v)/np.where(np.isfinite(r2),np.sum((d+v)**2,axis=1,keepdims=True),np.inf)**1.5-d/r2**1.5
    return (w@(expansion/r2**1.5)),w@exact
def coupling(x):
    res=np.zeros((M,3));f=np.zeros((21,3))
    for j in range(21):
        d=mpos[j]-xyz-x[ix]
        force=G*mm[j]*w[:,None]*d/np.sum(d*d,axis=1,keepdims=True)**1.5
        for k in range(3):res[:,k]+=np.bincount(ix,weights=force[:,k])
        f[j]-=force.sum(axis=0)
        dm=mpos-mpos[j];r2=np.sum(dm**2,axis=1)
        r2[j]=np.inf;f[j]+=G*mm[j]*((mm/r2**1.5)@dm)
    res[port,1]+=f[:,1].reshape(7,3).sum(1)
    torque=(b*(np.cos(np.repeat(q,3))*f[:,1]+np.sin(np.repeat(q,3))*f[:,2])).reshape(7,3).sum(1)
    return res,torque
def direct(x):
    ss=np.zeros((2,len(select),3))
    for k,i0 in enumerate(select):
        for j in np.flatnonzero(ix==i0):
            ss[:,k]+=G*w[j]*np.array(self_terms(xyz-xyz[j],x[ix]-x[i0]))
    res,tau=coupling(x)
    return ss+res[None,select],tau
sa,ta=direct(A);sb,tb=direct(A+U)
f=out[:,:3*M].reshape(2,3,M).transpose(0,2,1)[:,select]
def rel(a,b):return float(np.max(abs(a-b))/np.max(abs(b)))
m={'spring_relative':float(errK),'probe_sites':len(select),'E0_J':float(E),'strain_probe':float(ratio),
   'A_force_error_vs_taylor':rel(f[0],sa[0]),'delta_force_error_vs_taylor':rel(f[1],sb[0]-sa[0]),
   'delta_force_error_vs_exact':rel(f[1],sb[1]-sa[1]),'A_torque_error':rel(out[0,-7:],ta),
   'delta_torque_error':rel(out[1,-7:],tb-ta)}
print(json.dumps(m,indent=2))
assert m['A_force_error_vs_taylor']<1e-8 and m['delta_force_error_vs_taylor']<1e-7
assert m['delta_torque_error']<1e-5 and m['A_torque_error']<1e-10
(root/'data/force_test.json').write_text(json.dumps(m,indent=2)+'\n')
