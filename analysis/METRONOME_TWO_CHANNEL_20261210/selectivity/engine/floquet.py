"""Periodic-orbit shooting, continuation and finite-difference Floquet multipliers.
Run with the engine from three_metronomes.zip on PYTHONPATH.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import root
from engine import run
from experiment import prepare
out=Path(__file__).resolve().parent
# Physical scales for coordinates (m, m, rad, rad, rad, rad) and their time derivatives.
scale=np.array([.001,.001,.005,.7,.7,.7,.012,.012,.06,8.,8.,8.])
def step(u,R,T,n,mask=0):
    return run(u*scale,R,T,T/n,mask,n)[2]/scale
def shoot(guess,R,n,mask=0,zero=False):
    active=np.array([j for j in range(12) if not mask&(1<<(j%6))])
    def state(z):
        u=np.zeros(12);u[active]=z[:-1];return u
    def fun(z):
        u=state(z); T=z[-1];return np.r_[(step(u,R,T,n,mask)-u)[active],u[9]]
    if zero:
        from scipy.optimize import least_squares
        keep=[3,9] if mask&4 else [2,3,8,9]
        def lift(z):
            u=np.zeros(12)
            u[keep]=z[:-1]
            u[3:6]=u[3];u[9:12]=u[9]
            return u
        def reduced(z):
            u=lift(z)
            return np.r_[(step(u,R,z[-1],n,mask)-u)[keep],u[9]]
        def jac(z):
            hh=1e-6
            return np.column_stack([(reduced(z+hh*b)-reduced(z-hh*b))/(2*hh) for b in np.eye(len(z))])
        fit=least_squares(reduced,np.r_[guess[:-1][keep],guess[-1]],jac=jac,xtol=5e-14,gtol=5e-14,ftol=5e-14,max_nfev=100)
        u=lift(fit.x);T=fit.x[-1]
    else:
        fit=root(fun,np.r_[guess[:-1][active],guess[-1]],tol=1e-10)
        u=state(fit.x);T=fit.x[-1]
    error=np.max(abs(fun(np.r_[u[active],T])))
    if error>1e-8: raise ValueError((R,fit.message,error))
    eps=1e-6
    D=np.column_stack([((step(u+eps*np.eye(12)[i],R,T,n,mask)-step(u-eps*np.eye(12)[i],R,T,n,mask))/(2*eps))[active] for i in active])
    vals=np.linalg.eigvals(D); neutral=np.argmin(abs(vals-1))
    v=vals[neutral]; other=np.delete(vals,neutral);lead=other[np.argmax(abs(other))]
    ts,A,_=run(u*scale,R,T,T/n,mask,2)
    angles=A[:,3:6]; z=np.trapezoid(angles*np.exp(-2j*np.pi*ts[:,None]/T),ts,axis=0)*2/T
    gaps=np.angle(np.roll(z,-1)/z,deg=True)
    return np.r_[u,T],dict(R=round(R*1000,3),steps=n,mask=mask,period=T,amplitude=float(min(abs(z))),
            residual=error,neutral_error=abs(v-1),leading=abs(lead),real=lead.real,imag=abs(lead.imag),gap01=gaps[0],gap12=gaps[1])
