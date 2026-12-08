import json, platform, sys
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import sqrtm
import scipy.sparse as sp
import scipy.sparse.linalg as sl

eps=1.5; w=0.22331315034227964; h2=1-w*w; h=np.sqrt(h2)
B=eps/h2-1; fb=1+B; wd=np.sqrt(2-eps-w*w); hb=np.sqrt(1-wd*wd)
X=brentq(lambda x: 1/np.tanh(x)-1/x-B*(1+1/x),1e-5,60,xtol=1e-14)
R=X/h; Rb=X/hb; g=eps/(B*(h+1/R)); C=fb*(X*np.cosh(X)-np.sinh(X))/h

def profile(r):
    x=h*np.asarray(r); safe=np.where(x==0,1,x)
    return np.where(x<X,fb*(1+X)*np.exp(-X)*np.where(x==0,1,np.sinh(x)/safe),fb-C*h*np.exp(-x)/safe)

def ball(r):
    x=hb*r
    if x<X:
        a=X/np.sinh(X); s=a*np.sinh(x)/x if x>1e-7 else a*(1+x*x/6)
        ds=a*hb*(x*np.cosh(x)-np.sinh(x))/x**2 if x>1e-5 else a*hb*x/3
        return eps/hb**2-(eps/hb**2-1)*s,-(eps/hb**2-1)*ds
    v=Rb/r*np.exp(-hb*(r-Rb)); return v,-(hb+1/r)*v

def integ(fun,split):
    return quad(fun,0,split,epsabs=1e-9,epsrel=1e-11)[0]+quad(fun,split,np.inf,epsabs=1e-9,epsrel=1e-11)[0]

def riccati(L):
    def mat(s):
        a=s*s; c=2*w*s; mu=np.sqrt(h2+a+1j*c); z=mu/np.tanh(mu*R)
        yin=np.array([[z.real,-z.imag],[z.imag,z.real]])
        y0=-np.real(sqrtm(np.array([[h2+a,-c],[c,a]])))
        def rhs(r,y):
            Y=y.reshape(2,2); f=float(profile(r)); M=np.array([[h2+a,-c],[c,h2+a-eps/f]])
            return (M-Y@Y).ravel()
        sol=solve_ivp(rhs,(L,R),y0.ravel(),method='DOP853',rtol=1e-12,atol=1e-14)
        if not sol.success: raise RuntimeError(sol.message)
        return yin-sol.y[:,-1].reshape(2,2)-np.diag([g,0])
    s=brentq(lambda s:np.linalg.det(mat(s)),.2,.38,xtol=1e-14)
    return dict(L=L,s=s,svmin=np.linalg.svd(mat(s),compute_uv=False)[-1])

def eigen(Lp,Lm):
    n=Lp.shape[0]; I=sp.eye(n,format='csc'); Z=sp.csc_matrix((n,n))
    A=sp.bmat([[Z,Z,I,Z],[Z,Z,Z,I],[-Lp,Z,Z,2*w*I],[Z,-Lm,-2*w*I,Z]],format='csc')
    val,vec=sl.eigs(A,k=1,sigma=.33,which='LM',tol=1e-10,v0=np.ones(4*n))
    s=val[0]; z=vec[:,0]; residual=np.linalg.norm(A@z-s*z)/np.linalg.norm(z)
    lp=sl.eigsh(Lp,k=1,sigma=-.15,which='LM',tol=1e-11,v0=np.ones(n),return_eigenvectors=False)[0]
    return dict(s=float(s.real),imag=float(s.imag),lambda0=float(lp),residual=float(residual),phase_amp_norm=float(np.linalg.norm(z[n:2*n])/np.linalg.norm(z[:n])))

def fd(N,L=48.):
    dr=L/N; r=np.arange(1,N+1)*dr
    lap=sp.diags([-np.ones(N-1),2*np.ones(N),-np.ones(N-1)],[-1,0,1],format='csc')/dr**2
    k=int(np.floor(R/dr))-1; frac=(R-r[k])/dr
    q=sp.csc_matrix(([1-frac,frac],([k,k+1],[0,0])),shape=(N,1))
    lp=lap+h2*sp.eye(N,format='csc')-g/dr*(q@q.T)
    lm=lap+sp.diags(np.where(r<R,h2,h2-eps/profile(r)),format='csc')
    return dict(N=N,dr=dr,shell_fraction=frac,outer_dirichlet=L+dr,**eigen(lp,lm))

def aligned(N,L=48.):
    # P1 FEM, lumped mass; exact shell node; phase-potential quadrature split at R.
    ni=max(2,round(N*R/L)); no=N-ni
    r=np.r_[np.linspace(0,R,ni+1),np.linspace(R,L,no+1)[1:]]; dx=np.diff(r); m=(dx[:-1]+dx[1:])/2
    K=sp.diags([-1/dx[1:-1],1/dx[:-1]+1/dx[1:],-1/dx[1:-1]],[-1,0,1],format='csc')
    S=sp.diags(1/np.sqrt(m),format='csc'); lap=S@K@S
    shell=np.zeros(N-1); shell[ni-1]=g/m[ni-1]
    lp=lap+sp.diags(h2-shell,format='csc')
    # endpoint one-sided traces; trapezoidal potential mass lumping.
    left=np.where(r[1:-1]<=R,h2,h2-eps/profile(r[1:-1]))
    right=np.where(r[1:-1]<R,h2,h2-eps/profile(r[1:-1]))
    lm=lap+sp.diags((dx[:-1]*left+dx[1:]*right)/(2*m),format='csc')
    return dict(N=N,n_inner=ni,**eigen(lp,lm))

def gravity(alpha,nu=None,Qtarget=None):
    def rhs(r,z):
        f,fp=ball(r); V=f*f-2*eps*max(f-1,0)
        return [r*r*(V+fp*fp)-alpha*r*fp*fp*z[0],r*r*f*f-alpha*r*fp*fp*z[1]]
    opt=dict(method='DOP853',rtol=2e-11,atol=1e-12,dense_output=True,max_step=.12)
    a=solve_ivp(rhs,(0,Rb),[0,0],**opt); b=solve_ivp(rhs,(Rb,80),a.y[:,-1],**opt)
    assert a.success and b.success
    def mu(r,v):
        z=(a if r<Rb else b).sol(r); return z[0]+v*v*z[1]
    def compact(v):
        grid=np.linspace(.001,80,801); vals=np.array([alpha*mu(r,v)/r for r in grid]); i=int(vals.argmax())
        if alpha==0: return 0.,0.
        p=minimize_scalar(lambda r:-alpha*mu(r,v)/r,bounds=(grid[max(0,i-1)],grid[min(len(grid)-1,i+1)]),method='bounded',options={'xatol':1e-12})
        return -p.fun,p.x
    def charge(v):
        if compact(v)[0]>=1: raise ValueError('non-positive F')
        def integrand(r):
            f,_=ball(r); F=1-alpha*mu(r,v)/r if r else 1
            if F<=0: raise ValueError('non-positive F')
            return r*r*f*f/np.sqrt(F)
        return 8*np.pi*v*(quad(integrand,0,Rb,epsabs=1e-8,epsrel=1e-10)[0]+quad(integrand,Rb,80,epsabs=1e-8,epsrel=1e-10)[0])
    if Qtarget is not None:
        if compact(0)[0]>=1: raise ValueError('no untrapped zero-frequency slice')
        hi=wd
        if compact(hi)[0]>=1: hi=brentq(lambda v:compact(v)[0]-1,0,hi)*(1-1e-8)
        nu=brentq(lambda v:charge(v)-Qtarget,0,hi,xtol=1e-13)
    cm,rc=compact(nu)
    return dict(alpha=alpha,nu=nu,ADM=4*np.pi*mu(80,nu),Cmax=cm,r_Cmax=rc,Q=charge(nu))

def main():
    kap=brentq(lambda k:k*(1+1/np.tanh(k*R))-g,h,5,xtol=1e-14)
    u=lambda r:fb-float(profile(r)); Vd=4*np.pi*R**3/3
    J=quad(lambda r:4*np.pi*r*r*u(r)/eps,0,R,epsabs=1e-10)[0]
    K=2*eps*B*Vd-eps**2*J
    I=integ(lambda r:4*np.pi*r*r*ball(r)[0]**2,Rb)
    G=integ(lambda r:4*np.pi*r*r*ball(r)[1]**2,Rb)
    P=integ(lambda r:4*np.pi*r*r*(ball(r)[0]**2-2*eps*max(ball(r)[0]-1,0)),Rb)
    Q=2*wd*I; E=wd*wd*I+G+P
    n=np.array([0,0,1,0,1,0,1,1,0,1,0,1]); N=len(n)
    def ann(n):
        s=np.r_[1,np.cumprod(1-2*n[:-1])]; H=lambda s:np.sum(-s*np.roll(s,-1)+1.2*s*np.roll(s,-2)); p=s.copy(); p[1]*=-1
        return dict(H=H(s),dH=H(p)-H(s),n2=((1+(2*n-1)*(2*np.roll(n,-1)-1))//2).tolist())
    out=dict(environment=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),parameters=dict(eps=eps,omega=w,B=B,h2=h2,X=X,R=R,g=g,omega_dual=wd,R_ball=Rb),static=dict(volume=Vd,J=J,perimeter=Vd/h2-J,K_hole=K,G_hole=1.5*K,K_ball=E-wd*Q,G_ball=G,duality_ratio=B**-2.5,Q_ball=Q,E_ball=E,E_over_Q=E/Q,virial=G+3*(P-wd*wd*I),lambda0=h2-kap*kap),annni=[ann(n),ann(1-n)],phase_fractions_from_quoted_table=[100*14.6403/(6.4444+14.6403),100*1077.9792/(2184.8771+1077.9792)],riccati=[riccati(L) for L in (18,30,48)],fd=[fd(n) for n in (1000,2000,4000,8000,16000,32000)],aligned=[aligned(n) for n in (1000,2000,4000,8000,16000)],gravity_fixed_nu=[gravity(a,nu=wd) for a in (.001,.01,.0331,.045)],gravity_fixed_Q=[gravity(a,Qtarget=Q) for a in (.01,.0331,.045,.08)])
    out['aligned_richardson']=(4*out['aligned'][-1]['s']-out['aligned'][-2]['s'])/3
    assert abs(out['static']['K_ball']/K-B**-2.5)<1e-9
    assert abs(out['riccati'][-1]['s']-out['aligned_richardson'])<1e-6
    path=Path(__file__).with_name('RESULTS.json'); path.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n'); print(json.dumps(out,indent=2,allow_nan=False))

if __name__=='__main__': main()
