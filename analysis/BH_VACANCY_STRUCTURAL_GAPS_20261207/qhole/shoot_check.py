"""Independent two-domain collocation of the full growing-mode equations."""
import json
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from qhole import EPS, compute, radial_solution
from spectrum import interface


def test(w,L,n):
    h,fc,_,profile,_=radial_solution(2,w)
    R,g,kc=interface(w); k=kc/2; r0=1.e-6
    def domain(r,y,s,outer):
        u,up,v,vp=y
        phase=h*h-EPS/(fc+profile(h*r,False)[0]) if outer else h*h
        return np.array([up,(h*h+k*k+s*s)*u-2*w*s*v-up/r,
                         vp,(phase+k*k+s*s)*v+2*w*s*u-vp/r])
    def ode(t,y,p):
        return np.vstack(((R-r0)*domain(r0+t*(R-r0),y[:4],p[0],False),
                          (L-R)*domain(R+t*(L-R),y[4:],p[0],True)))
    def boundary(a,b,p):
        s=p[0]; a0=h*h+k*k+s*s
        return [a[1]-r0/2*(a0*a[0]-2*w*s*a[2]),a[3]-r0/2*(a0*a[2]+2*w*s*a[0]),
                b[0]-1.,a[4]-b[0],a[6]-b[2],a[7]-b[3],a[5]-b[1]+g*b[0],b[4],b[6]]
    t=np.linspace(0,1,n)
    ri=r0+t*(R-r0); ro=R+t*(L-R)
    ui=np.cosh(ri)/np.cosh(R);du=np.sinh(ri)/np.cosh(R);uo=np.exp(R-ro)
    guess=np.vstack((ui,du,-.2*ui,-.2*du,uo,-uo,-.2*uo,.2*uo))
    sol=solve_bvp(ode,boundary,t,guess,p=[.4],tol=2e-8,max_nodes=5000)
    if not sol.success: raise RuntimeError(sol.message)
    return dict(outer_radius=L,growth=sol.p[0],residual=float(np.max(sol.rms_residuals)),
                endpoint_residual=float(np.max(np.abs(boundary(sol.y[:,0],sol.y[:,-1],sol.p)))))


if __name__=='__main__':
    w=brentq(lambda w:compute(2,w)['E_rel'],0,.44,xtol=1e-14)
    rows=[test(w,L,230) for L in (26.,39.)]
    assert abs(rows[0]['growth']-rows[1]['growth'])<2e-8
    print(json.dumps(rows,indent=2))
