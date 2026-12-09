"""Axially modulated, azimuthally symmetric perturbations of the cylindrical Q-hole."""
import json
import numpy as np
from scipy import sparse
from scipy.optimize import brentq
from scipy.sparse.linalg import spsolve
from scipy.special import i0e, i1e, k0e, k1e
from qhole import EPS, compute, radial_solution


def interface(w):
    h,fc,X,profile,_=radial_solution(2,w)
    R=X/h
    strength=EPS/(h*profile(X,True)[1])
    def jump(p):
        return p*(i1e(p*R)/i0e(p*R)+k1e(p*R)/k0e(p*R))-strength
    upper=2*h
    while jump(upper)<0:
        upper*=2
    p=brentq(jump,h,upper,xtol=1e-14)
    return R,strength,np.sqrt(p*p-h*h)


def mesh_test(w,k,n_inner,outer_radius):
    h,fc,X,profile,_=radial_solution(2,w)
    R,strength,kcrit=interface(w)
    n_outer=int(np.ceil((outer_radius-R)/(R/n_inner)))
    r=np.r_[np.linspace(0,R,n_inner+1),np.linspace(R,outer_radius,n_outer+1)[1:]]
    dr=np.diff(r)
    grad=(r[1:]+r[:-1])/(2*dr)
    diag=np.r_[grad,0.]+np.r_[0.,grad]
    stiffness=sparse.diags([-grad[:-1],diag[:-1],-grad[:-1]],[-1,0,1],format='csc')
    weight=np.zeros_like(r);phase=np.zeros_like(r)
    # Lump the integrals of r N_i and r V_minus N_i; split the cells at R.
    for t in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
        pts=r[:-1]+t*dr
        pim=np.full_like(pts,h*h)
        outside=pts>R
        f=fc+profile(h*pts[outside],False)[0]
        pim[outside]-=EPS/f
        for sl,shape in [(slice(None,-1),1-t),(slice(1,None),t)]:
            weights=.5*dr*pts*shape
            weight[sl]+=weights
            phase[sl]+=weights*pim
    M=sparse.diags(weight[:-1],format='csc')
    K0=stiffness+h*h*M
    Km=stiffness+sparse.diags(phase[:-1],format='csc')
    n=len(r)-1
    source=np.zeros(2*n);source[n_inner]=1.
    def secular(s):
        shift=(s*s+k*k)*M
        mix=2*w*s*M
        op=sparse.bmat([[K0+shift,-mix],[mix,Km+shift]],format='csc')
        return strength*R*spsolve(op,source)[n_inner]-1
    assert secular(0)>0 and secular(2*kcrit)<0
    return brentq(secular,0,2*kcrit,xtol=5e-13)


def main():
    w=brentq(lambda w:compute(2,w)['E_rel'],0,.44,xtol=1e-14)
    R,strength,kcrit=interface(w)
    phase_k=kcrit/2
    tests=[dict(n=n,L=L,growth=mesh_test(w,phase_k,n,L))
           for n,L in [(48,35.),(96,35.),(192,35.),(192,50.)]]
    assert abs(tests[-1]['growth']-tests[-2]['growth'])<2e-6
    assert abs(tests[-1]['growth']-tests[1]['growth'])<2e-4
    return dict(omega=w,R=R,delta_shell_strength=strength,k_critical=kcrit,
                lambda_min=2*np.pi/kcrit,example_k=phase_k,mesh=tests)


if __name__=='__main__':
    print(json.dumps(main(),indent=2,allow_nan=False))
