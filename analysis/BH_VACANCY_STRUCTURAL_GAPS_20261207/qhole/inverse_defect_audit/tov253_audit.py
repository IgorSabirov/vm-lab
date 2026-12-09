"""Independent numerical audit of ToV #253 checks.
Run: python tov253_audit.py
Dependencies: numpy, scipy. No external data or network.
Vacancy background subtraction and Q-ball vacuum boundary are distinct sectors.
"""
import numpy as np
from fractions import Fraction as F
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import i0e, i1e
from scipy.sparse import diags, bmat, eye
from scipy.sparse.linalg import spsolve


def root(w,kind):
    h=np.sqrt(1-w*w); B=1.5/h**2-1
    def eq(x):
        a=1/np.tanh(x)-1/x
        return a-B*(1+1/x) if kind=='vac' else B*a-(1+1/x)
    upper=2.
    while eq(upper)<0: 
        upper*=2
        if upper>1e9: raise ValueError('no root')
    return brentq(eq,1e-4,upper,xtol=1e-13)


def calc(w,kind, tol=1e-10):
    h=np.sqrt(1-w*w); fb=1.5/h**2; B=fb-1; X=root(w,kind); R=X/h
    def inner(r):
        x=h*r
        s=(np.sinh(x)/x if x else 1)*X/np.sinh(X)
        ds=h*X/np.sinh(X)*(x*np.cosh(x)-np.sinh(x))/x**2 if x else 0.
        return (s,ds) if kind=='vac' else (fb-B*s,-B*ds)
    def outer(r):
        v=R/r*np.exp(-h*(r-R)); dv=-(h+1/r)*v
        return (fb-B*v,-B*dv) if kind=='vac' else (v,dv)
    bg=fb if kind=='vac' else 0.
    V=lambda f:f*f-3*max(f-1,0)
    # avoid cancellation in outer region by using analytic differences
    def parts(r,fn):
        f,fp=fn(r)
        delta=f-bg
        # tail differences can be represented more accurately
        if fn is outer and kind=='vac': delta=-B*R/r*np.exp(-h*(r-R))
        dI=delta*(2*bg+delta)
        dV=dI-3*(max(f-1,0)-max(bg-1,0))
        if fn is outer and kind=='vac': dV=dI-3*delta
        return np.array([dI,fp*fp,dV])*4*np.pi*r*r
    vals=[]; errs=[]
    for j in range(3):
        a,ea=quad(lambda r:parts(r,inner)[j],0,R,epsabs=tol,epsrel=tol)
        b,eb=quad(lambda r:parts(r,outer)[j],R,np.inf,epsabs=tol,epsrel=tol)
        vals.append(a+b); errs.append(ea+eb)
    I,G,P=vals
    Q=2*w*I; E=w*w*I+G+P; F=E-w*Q
    return dict(w=w,h=h,fb=fb,B=B,X=X,R=R,center=inner(0)[0],fp_in=inner(R)[1],fp_out=outer(R)[1],I=I,G=G,P=P,Q=Q,E=E,F=F,virial=G+3*(P-w*w*I),errors=errs,EQ=E/Q)


def radial_s(d,n,L):
    w,h,R,fb,B=(d[x] for x in ('w','h','R','fb','B'))
    dx=R/n
    m=int(np.ceil(L/dx))
    r=np.arange(1,m)*dx
    x=h*r
    inside=np.arange(1,m)<n
    f=np.empty_like(r)
    f[inside]=d['X']/np.sinh(d['X'])*np.sinh(x[inside])/x[inside]
    f[~inside]=fb-B*R/r[~inside]*np.exp(-h*(r[~inside]-R))
    H=(~inside).astype(float); H[n-1]=0.5
    T=diags([-np.ones(m-2)/dx**2,2*np.ones(m-1)/dx**2,-np.ones(m-2)/dx**2],[-1,0,1],format='csc')
    Id=eye(m-1,format='csc')
    L0=T+h*h*Id
    Lm=L0-diags(1.5/f*H,format='csc')
    g=1.5/abs(d['fp_in'])
    e=np.zeros(2*(m-1));e[n-1]=1
    def F(s):
        c=2*w*s*Id
        mat=bmat([[L0+s*s*Id,-c],[c,Lm+s*s*Id]],format='csc')
        return g*spsolve(mat,e)[n-1]/dx-1
    return m*dx,brentq(F,.02,1,xtol=1e-12),F(.328550787378)


def self_J(R,h):
    X=h*R; v=4*np.pi/3*R**3
    S=4*np.pi/h**3*(X*np.cosh(X)-np.sinh(X))
    return v/h**2-(X+1)*np.exp(-X)/h**2*S



def main():
    ep=F(3,2)
    wq=F("0.22331315034227964")
    fq=ep/(1-wq*wq); nu=wq/(1-wq*wq)**2
    for A,omega,k in [(F(2),F(1,2),F(0)),(ep,F(8,9),F(8,9)),(fq,wq,F(0)),(ep,nu,nu)]:
        assert A*(1-omega*omega+k*k)==ep
    assert 2*F(2)**2*F(1,2)==2*ep**2*F(8,9)==4
    assert 2*wq*fq*fq==2*nu*ep*ep
    print("Plane waves: q=4, j_A=0, j_B=-4; exact fractions")
    print("Generalization: nu, q, period:",float(nu),float(2*wq*fq*fq),2*np.pi/float(nu))
    w=float(wq); wd=np.sqrt(.5-w*w)
    h2=1-w*w; ma2=1+3*w*w
    print("Dispersion: h^2, m_a^2, c_s:",h2,ma2,np.sqrt(h2/ma2))
    for k in (0,.01,.1,1,10):
        yplus=k*k+ma2/2+np.sqrt(ma2**2+16*w*w*k*k)/2
        yminus=k*k*(k*k+h2)/yplus
        assert yminus>=0 and yplus>0
        print("k, Omega_minus^2, Omega_plus^2:",k,yminus,yplus)
    print("Dispersion derivative lower bound:",h2/ma2)
    np.random.seed(42)
    theta=np.random.uniform(0,2*np.pi,1000)
    rng=np.random.default_rng(20261208)
    for A in (np.ones(len(theta)),rng.lognormal(size=len(theta))):
        weights=A/A.sum()
        C=abs(weights@np.exp(1j*theta))
        D=np.sum((weights[:,None]*weights[None,:])*(1-np.cos(theta[:,None]-theta[None,:])))
        assert abs(D-(1-C*C))<1e-12
        print("Coherence C, C^2, double sum, residual:",C,C*C,D,D-(1-C*C))
    samples=[]
    for _ in range(20):
        t=rng.uniform(0,2*np.pi,(500,1000))
        samples.extend(abs(np.exp(1j*t).mean(axis=1))**2)
    print("MC E[C^2], standard error, theory:",np.mean(samples),np.std(samples,ddof=1)/np.sqrt(len(samples)),.001)
    for c in (.5,.8,.9,.95,.99,.999,.9999):
        k=brentq(lambda k:i1e(k)/i0e(k)-c,0,2/(1-c))
        rate=k*(c-1)-np.log(i0e(k))
        asym=.5*np.log(np.pi/(1-c))-.5
        print("Rate c, k*, I(c), asymptotic, difference:",c,k,rate,asym,rate-asym)
    W=lambda f:.75*min(f*f,(f-2)**2)
    assert np.allclose([W(f) for f in np.linspace(0,2,101)],[W(2-f) for f in np.linspace(0,2,101)])
    sigma=2*(quad(lambda f:np.sqrt(W(f)),0,1)[0]+quad(lambda f:np.sqrt(W(f)),1,2)[0])
    assert np.isclose(sigma,np.sqrt(3))
    print("Self-dual wall sigma:",sigma)
    a=calc(w,'vac'); b=calc(wd,'ball')
    for label,d in [('vacancy',a),('Q-ball',b)]:
        print(label)
        for key,val in d.items():
            print(f"  {key}: {val}")
        assert abs(d['fp_in']-d['fp_out'])<1e-11
        assert abs(d['virial'])<1e-7
    assert abs(a['X']-b['X'])<1e-11
    assert np.isclose(b['B'],1/a['B'])
    assert b['EQ']<1
    def Q(w): return calc(w,'ball')['Q']
    for dw in (1e-3,1e-4,1e-5,1e-6,1e-7):
        slope=(Q(wd+dw)-Q(wd-dw))/(2*dw)
        print("domega, Qprime:",dw,slope)
        assert slope<0
    slope=(Q(wd+1e-6)-Q(wd-1e-6))/(2e-6)
    print("Rank-one test Qprime/(2I):",slope/(2*b['I']))
    print("Fixed-charge scale curvature:",3*b['Q']**2/b['I']+6*b['P'])
    eigen=[]
    for d in (a,b):
        g=1.5/abs(d['fp_in']); R=d['R']; h=d['h']
        kap=brentq(lambda k:k*(1+1/np.tanh(k*R))-g,1e-9,g)
        eig=h*h-kap*kap
        eigen.append(eig/(h*h))
        print("L+ radial eigenvalue, scaled:",eig,eig/(h*h))
    assert np.isclose(*eigen)
    roots=[]
    for n in (64,128,256,512,1024):
        L,s,res=radial_s(a,n,35)
        roots.append(s)
        print("Vacancy mode n, L, s, residual at reference:",n,L,s,res)
    rich=(4*roots[-1]-roots[-2])/3
    print("Richardson extrapolation:",rich)
    for L in (20,25,50):
        print("Vacancy box test:",radial_s(a,512,L))
    h=a['h']; R=2.; d=5.
    S=4*np.pi/h**3*(h*R*np.cosh(h*R)-np.sinh(h*R))
    U=lambda d:-1.5**2*S*S*np.exp(-h*d)/(2*np.pi*d)
    for d in (5,6,7,8,10):
        print("Yukawa d, U, dU/dd:",d,U(d),-U(d)*(h+1/d))
    d=5.
    j2=2*self_J(R,h)+2*S*S*np.exp(-h*d)/(4*np.pi*d)
    js=self_J(2**(1/3)*R,h)
    assert js>j2
    print("Equal-volume example: J(two spheres), J(ball), F(ball)-F(two spheres):",j2,js,-1.5**2*(js-j2))
    print("All implemented assertions passed. No nonlinear evolution or R140 mapping was tested.")

if __name__=='__main__':
    main()
