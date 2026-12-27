"""Pulse response from a direct Fermi integral and comoving temperatures using ln(a).
Shared inputs with LINX are the constants, QED tables, MeV collision tables and equations.
No JAX, LINX import, original run.py functions, saved trajectory or BBN outputs are used.
"""
import csv, math, sys, os
from pathlib import Path
from math import pi, exp, expm1, sqrt, log
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from scipy.optimize import brentq
tables=next(Path(p)/'linx/data/background' for p in sys.path if (Path(p)/'linx/data/background').is_dir())
hbar=6.582119e-22
me=.51099895
T0=1e11/1.160451812e10
Tend=6e7/1.160451812e10
gamma=pi**2/15
cnu=.875*(4/11)**(4/3)
Hfac=sqrt(8*pi/3*6.70883e-45)/hbar
def qed(f):
    t,p2,p3=np.loadtxt(tables/f)[::-1].T
    return CubicSpline(t,p2+p3)
p0=qed('QED_P_int.txt')
p1=qed('QED_dP_intdT.txt')
f=np.loadtxt(tables/'MB_coefficients.txt')
c1=4*(.727**2+.233**2+2*(.273**2+.233**2))
c2=4*(.727-2*.273)*.233
fac=(1.1663787e-11)**2/pi**5/hbar
def table(n,k):
    # q = p/T; e includes rest energy in units of T. 4 spin/charge states.
    xx=np.linspace(-.03,log(T0/Tend)+.17,n)
    T=T0*np.exp(-xx)
    q,w=roots_legendre(k); q=(q+1)*24; w*=24*2/pi**2*q**2
    e=np.hypot(q,me/T[:,None])
    ff=1/(np.exp(e)+1)
    rho=gamma+(e*ff)@w+(T*p1(T)-p0(T))/T**4
    rp=4*gamma/3+((e+q*q/(3*e))*ff)@w+p1(T)/T**3
    der=4*gamma+(e**2*ff*(1-ff))@w+(p1(T)+T*p1(T,1)-p0(T,1))/T**3
    a,b=[fac*v*np.interp(me/T,f[:,0],c1*f[:,i]+c2*f[:,i+1]) for v,i in [(32,1),(56,5)]]
    return CubicSpline(xx,np.column_stack((rho,rp,der,a,b)))
def solve(S,u0,y0,Ttarget,R,step):
    def rhs(u,y):
        g,n=y # log(a T_gamma / T_init), log(a T_nu / T_init)
        T=T0*exp(g-u)
        e,rp,d,A,B=S(u-g)
        rn=3*.875*gamma*exp(4*(n-g))
        rd=R*gamma*exp(4*(y0[0]-g))
        H=Hfac*T*T*sqrt(e+rn+rd)
        q=T**5/H*(-A*expm1(9*(n-g))-B*exp(4*(n-g))*expm1(n-g))
        return 1-(3*rp+q)/d,q/(4*rn)
    def stop(u,y):return u-y[0]-log(T0/Ttarget)
    stop.terminal=True
    out=solve_ivp(rhs,(u0,log(T0/Ttarget)+.6),y0,method='LSODA',events=stop,max_step=step,
                  rtol=5e-10,atol=2e-12)
    assert out.success and out.status==1
    return out.t[-1],out.y[:,-1]
def run(w,extra=False):
    for n,k,h in [(768,64,.06),(1536,96,.03),(3072,128,.015)]:
        S=table(n,k)
        if extra and n<3072:continue
        for T in ([.1542,.1633] if extra else ([.158] if n<3072 else [.158,.1,.25])):
            u0,y0=solve(S,0.,(0.,0.),T,0.,h)
            def neff(R):
                u,(g,z)=solve(S,u0,y0,Tend,R,h)
                return (3*.875*exp(4*(z-g))+R*exp(4*(y0[0]-g)))/cnu
            base=neff(0.)
            crit=brentq(lambda x:neff(x)-base-.3,.001,.5,xtol=1e-7)
            for case,ratio in [('A',19/144),('B',5/36)]:
                for F in [.5,1.]:
                    N=neff(F*ratio)
                    row=[n,k,h,T,case,F,base,N,N-base,crit,crit/ratio]
                    print(row,flush=True)
                    w.writerow(row)
if __name__=='__main__':
    extra="--extra" in sys.argv
    with Path("results/threshold.csv" if extra else "results/independent.csv").open("w") as handle:
        w=csv.writer(handle)
        w.writerow('nodes momentum_points max_step T_MeV case F N_base N_eff delta_N_eff R_at_0.30 F_at_0.30'.split())
        run(w,extra)
