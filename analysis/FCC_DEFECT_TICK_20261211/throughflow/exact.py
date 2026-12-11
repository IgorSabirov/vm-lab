"""Retarded point Green function and bath-resolved velocity spectra, without a bath at the port."""
import numpy as np
import pandas as pd
from scipy.optimize import root,brentq,minimize_scalar
def slab(n,h,gamma):
    k=2*np.pi*np.arange(n//2+1)/n
    x,y=np.meshgrid(k,k,indexing='ij')
    mult=np.full(k.size,2);mult[[0,-1]]=1;w=np.outer(mult,mult)/n**2
    base=np.zeros((*x.shape,3,3)); U=np.zeros_like(base,dtype=complex); face=np.zeros((3,3))
    for a,b,c in [(1,1,0),(1,-1,0),(1,0,1),(-1,0,1),(0,1,1),(0,-1,1)]:
        edge=np.array([a,b,c]); E=np.outer(edge,edge)/2;ph=a*x+b*y
        if c:
            face+=E;U-=np.exp(1j*ph)[:,:,None,None]*E
        else:base+=2*(1-np.cos(ph))[:,:,None,None]*E
    L=U.swapaxes(-1,-2).conj()
    I=np.eye(3); fullI=np.broadcast_to(I,U.shape).astype(complex)
    def evaluate(s,noise=False):
        surface=base+face+I*(s*s+s*gamma); interior=base+2*face+I*s*s
        mat=surface.copy();rhs=fullI
        for i in range(h-1):
            if noise:
                # Eliminate the last unprocessed layer, retaining transfer from its reservoir.
                both=np.linalg.solve(mat,np.concatenate([L,rhs],axis=-1))
                rhs=-U@both[:,:,:,3:]; local=both[:,:,:,:3]
            else:local=np.linalg.solve(mat,L)
            mat=(surface if i==h-2 else interior)-U@local
        G=np.linalg.inv(mat); gy=G[:,:,1,:]
        g=np.sum(w*gy[:,:,1])
        if not noise:return g
        yy=G@rhs
        near=np.sum(w*np.sum(abs(gy)**2,axis=-1))-abs(g)**2
        far=np.sum(w*np.sum(abs(yy[:,:,1,:])**2,axis=-1))
        identity=abs(near+abs(g)**2+far+g.imag/(gamma*s.imag))
        return g,near,far,identity
    return evaluate

def pole(slab,m,gamma,seed):
    def f(x):
        s=complex(*x)
        d=1+((m-1)*s*s-gamma*s)*slab(s)
        return [d.real,d.imag]
    v=root(f,[seed.real,seed.imag],tol=1e-11)
    assert np.linalg.norm(f(v.x))<1e-10
    return complex(*v.x)

def main():
    gamma=.35; bare=slab(64,32,gamma); m=.25; w0=3.6456916280565093
    s0=pole(bare,m,gamma,-.02+1j*w0)
    rows=[]
    def psd(om):
        s=1j*om;g,near,far,err=bare(s,True)
        assert err<1e-6
        ans=[]
        for mass in (.25,1):
            den=abs(1+((mass-1)*s*s-gamma*s)*g)**2
            a=2*gamma*om**2*near/den; b=2*gamma*om**2*far/den
            ans.append((om,mass,.75*a+1.25*b,1.25*a+.75*b,a+b,a,b,err))
        return ans
    grid=np.unique(np.r_[np.linspace(3.48,3.82,86),np.linspace(.2,3.2,45),w0])
    for om in grid: rows.extend(psd(om))
    df=pd.DataFrame(rows,columns=['omega','mass','psd_cold_at_defect','psd_hot_at_defect','psd_equilibrium_T1','top_coefficient','bottom_coefficient','green_identity_error'])
    df.to_csv('data/thermal_spectrum.csv',index=False)
    fun=lambda x:psd(x)[0][2]
    peak=minimize_scalar(lambda x:-fun(x),bounds=(3.6,3.69),method='bounded',options={'xatol':1e-11})
    mx=fun(peak.x); left=brentq(lambda x:fun(x)-mx/2,3.45,peak.x);right=brentq(lambda x:fun(x)-mx/2,peak.x,3.85)
    checks=[]
    for n,h in [(64,32),(80,32),(64,8)]:
        z=s0 if (n,h)==(64,32) else pole(slab(n,h,gamma),m,gamma,s0)
        checks.append([n,h,gamma,-z.real,z.imag,1/(-z.real),z.imag/(2*np.pi*(-z.real))])
    pd.DataFrame(checks,columns=['N','H','gamma','kappa_amplitude','omega_pole','amplitude_efold_time','amplitude_efold_cycles']).to_csv('data/poles.csv',index=False)
    pd.DataFrame([[peak.x,mx,left,right,right-left]],columns=['omega_max','max_S','left_half','right_half','FWHM']).to_csv('data/linewidth.csv',index=False)
if __name__=='__main__':main()
