"""Independent surface Green function by eliminating FCC layers in lateral Fourier space."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.sparse.linalg import cg, LinearOperator
from fcc import assemble

def green(n,h):
    k=2*np.pi*np.arange(n)/n
    kx,ky=np.meshgrid(k,k,indexing='ij')
    # Mirroring kx or ky preserves the diagonal yy response.
    kx=kx[:n//2+1,:n//2+1]; ky=ky[:n//2+1,:n//2+1]
    mult=np.full(n//2+1,2); mult[[0,-1]]=1
    weights=np.outer(mult,mult)/n**2
    base=np.zeros((*kx.shape,3,3))
    upper=np.zeros_like(base,dtype=complex); boundary=np.zeros((3,3))
    for edge in [(1,1,0),(1,-1,0),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1)]:
        ex,ey,ez=edge; ee=np.outer(edge,edge)/2; ph=ex*kx+ey*ky
        if ez:
            upper-=np.exp(1j*ph)[:,:,None,None]*ee
            boundary+=ee
        else: base+=2*(1-np.cos(ph))[:,:,None,None]*ee
    lower=upper.swapaxes(-1,-2).conj()
    def bare(z):
        surface=base+boundary-z*np.eye(3); inner=surface+boundary
        a=surface.copy()
        for i in range(h-1):
            a=(surface if i==h-2 else inner)-upper@np.linalg.solve(a,lower)
        return np.sum(weights*np.linalg.inv(a)[:,:,1,1])
    return bare
def main():
    summary=pd.read_csv('data/summary.csv')
    checks=[]
    for n,h,label in [(64,32,'main'),(64,8,'thickness'),(80,32,'width')]:
        bare=green(n,h)
        for row in summary[summary.label==label].itertuples():
            mass=row.mass; M=n*n*h/2+mass-1; g=row.gamma
            def Y(om):
                z=om**2-1j*g*om
                G=bare(z)
                return 1j*om*(G/(1-z*(mass-1)*G)+1/(M*z))
            predicted=row.omega_pred
            root=brentq(lambda om:Y(om).imag,predicted-.01,predicted+.01,xtol=3e-13)
            checks.append([n,h,mass,predicted,root,abs(predicted-root),np.sqrt(row.P*Y(root).real)])
    df=pd.DataFrame(checks,columns=['N','H','mass','lanczos','exact_green','abs_difference','exact_speed'])
    df.to_csv('data/green_check.csv',index=False)
    assert df.abs_difference.max()<4e-8
    # Construct the off-band polarized eigenvector on the full real-space lattice.
    n=64; h=32; m=.25
    ids,xyz,i,j,B,K=assemble(n,h); del i,j,B
    spec=np.loadtxt('data/spec_N64_H32_m0.250000_K220.csv',delimiter=',',skiprows=1)
    above=spec[:,0]>8+1e-8
    lam=np.average(spec[above,0],weights=spec[above,1])
    b=np.zeros(K.shape[0]); point=ids[0,0,0]; b[3*point+1]=1.
    op=LinearOperator(K.shape,matvec=lambda u:lam*u-K@u)
    v,info=cg(op,b,rtol=2e-13);assert info==0
    masses=np.ones(len(xyz));masses[point]=m
    mv=np.repeat(masses,3)*v
    residual=np.linalg.norm(K@v-lam*mv)/np.linalg.norm(lam*mv)
    assert residual<1e-10
    v2=masses*(v.reshape(-1,3)**2).sum(axis=1);v2/=v2.sum()
    x,y,z=xyz.T
    radius=np.sqrt(np.minimum(x,n-x)**2+np.minimum(y,n-y)**2+z*z)
    data=[[lam,np.sqrt(lam),residual,v2[point],v2[radius<=2].sum(),v2[radius<=4].sum(),v2[z>=8].sum()]]
    pd.DataFrame(data,columns=['lambda','omega','relative_eigen_residual','site_fraction','r_le_2','r_le_4','z_ge_8']).to_csv('data/localization.csv',index=False)
if __name__=='__main__':main()
