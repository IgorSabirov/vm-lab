"""Stationary spherical / cylindrical Q-holes on one nongravitating condensate."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec, simpson
from scipy.optimize import brentq
from scipy.special import i0e, i1e, k0e, k1e

EPS = 1.5  # M=v=1; eq. (16) of arXiv:1609.05568v3.


def radial_solution(d, w):
    if d not in (2, 3) or not 0 <= w < .5:
        raise ValueError('This example uses epsilon=1.5 and 0 <= omega/M < 1/2')
    h = np.sqrt(1-w*w)
    fc = EPS/h**2
    b = fc-1
    def slopes(x):
        if d == 2:
            return i1e(x)/i0e(x), k1e(x)/k0e(x)
        return 1/np.tanh(x)-1/x, 1+1/x
    def mismatch(x):
        left, right = slopes(x)
        return left-b*right
    top=4.
    while mismatch(top)<0:
        top*=2
    X=brentq(mismatch,.0001,top,xtol=1e-14)
    def profile(x,inside):
        # Return f-fc and df/dx for x = r sqrt(1-omega^2).
        if inside:
            if d==2:
                fac=np.exp(x-X)/i0e(X)
                return fac*i0e(x)-fc,fac*i1e(x)
            val=(X/np.sinh(X))*np.sinh(x)/np.where(x==0,1,x)
            val=np.where(x==0,X/np.sinh(X),val)
            nz=np.maximum(x,1e-5)
            logder=np.where(x < 1e-5,x/3,1/np.tanh(nz)-1/nz)
            return val-fc,val*logder
        if d==2:
            fac=b*np.exp(X-x)/k0e(X)
            return -fac*k0e(x),fac*k1e(x)
        diff=-b*(X/x)*np.exp(X-x)
        return diff,-diff*(1+1/x)
    return h,fc,X,profile,mismatch(X)


def compute(d,w,check_grid=False):
    h,fc,X,profile,jump = radial_solution(d,w)
    surface = 2*np.pi if d==2 else 4*np.pi
    def integrand(x,inside):
        diff, fx = profile(x,inside)
        f=fc+diff
        dsq=diff*(f+fc)
        dv=dsq+2*EPS*(fc-1) if inside else diff*(f+fc-2*EPS)
        grad=(h*fx)**2
        # The last component is minus the background-subtracted pressure in
        # a direction without a field gradient (longitudinal for the cylinder).
        components=np.array([2*w*dsq, w*w*dsq+grad+dv, grad, grad+dv-w*w*dsq])
        return surface*x**(d-1)/h**d*components
    def integral(a,b,inside):
        return quad_vec(lambda x:integrand(x,inside),a,b,epsabs=1e-10,epsrel=2e-12)[0]
    Q,E,G,omega_ex=integral(0,X,True)+integral(X,np.inf,False)
    result=dict(d=d,omega=float(w),background_amplitude=fc,r_match=X/h,
                central_amplitude=float(fc+profile(0.,True)[0]),Q_rel=Q,E_rel=E,
                gradient=G,grand_excess=omega_ex,virial_residual=omega_ex-2*G/d,
                matching_residual=jump)
    if d==2: result['longitudinal_tension']=omega_ex
    if check_grid:
        for n in (256,512):
            out=np.zeros(4)
            for a,b,inside in [(0,X,True),(X,X+48,False)]:
                x=np.linspace(a,b,n+1)
                out+=simpson(integrand(x,inside),x=x,axis=-1)
            scale=np.maximum(1,np.maximum(np.abs([Q,E,G,omega_ex]),G))
            result[f'simpson_{n}_scaled_error']=float(np.max(np.abs(out-[Q,E,G,omega_ex])/scale))
    return result


def main():
    rows=[compute(d,w,True) for w in (.1,.30,.40) for d in (2,3)]
    zeros=[compute(d,brentq(lambda w:compute(d,w)['E_rel'],0,.44,xtol=1e-14),True) for d in (2,3)]
    common=compute(3,zeros[0]['omega'],True)
    for row in rows+zeros+[common]:
        assert abs(row['virial_residual'])<1e-9*row['gradient']
        assert row['central_amplitude']>0 and row['Q_rel']<0
        assert row['simpson_512_scaled_error']<3e-5
    assert all(abs(r['E_rel'])<1e-9*r['gradient'] for r in zeros)
    return dict(model='piecewise parabolic relativistic complex scalar; flat spacetime',units='M=v=1',
                epsilon=EPS,examples=rows,energy_zeros=zeros,sphere_at_cylinder_zero=common)


if __name__=='__main__':
    data=main()
    print(json.dumps(data,indent=2,allow_nan=False))
