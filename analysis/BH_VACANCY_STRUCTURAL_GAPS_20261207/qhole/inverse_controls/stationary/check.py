"""Off-shell duality, Yukawa free boundary and a continuum radial growth-rate check."""
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import sqrtm
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT.parent / "inverse_defect_audit"))
from evolve import B, BG, EPS, H, R, W
from tov253_audit import calc


def W_eff(f, h2):
    return h2*f*f - 2*EPS*np.maximum(f-1, 0.)


def nonradial(d):
    # Periodic off-shell fields in x. The physical boxes have different side lengths.
    n = 32
    dx = 2*np.pi/n
    axes = np.meshgrid(*([np.arange(n)*dx]*d), indexing="ij")
    wave = sum(i*np.cos(x) for i,x in enumerate(axes,1)) / sum(range(1,d+1))
    f = BG*(.5 + .3*wave + .08*np.prod([np.sin(x) for x in axes],axis=0))
    dual = (BG-f)/B
    def statistics(a, h, bg):
        lap = sum(np.roll(a,1,j)-2*a+np.roll(a,-1,j) for j in range(d))/dx**2
        residual = lap-a+EPS/h**2*(a>1)
        grad = sum(((np.roll(a,-1,j)-a)*h/dx)**2 for j in range(d))
        energy = np.sum(grad+W_eff(a,h*h)-W_eff(bg,h*h))*(dx/h)**d
        return residual, energy
    first, K = statistics(f,H,BG)
    second, Kdual = statistics(dual,H*np.sqrt(B),0.)
    scale = B**(-1-d/2)
    residual = float(np.max(abs(second+first/B)))
    ratio_error = abs(Kdual/K-scale)
    assert np.min(f)<1<np.max(f) and np.min(dual)>=0
    assert residual<1e-10 and ratio_error<1e-11
    return dict(d=d, field_range=[f.min(),f.max()], K=K, K_dual=Kdual, expected_ratio=scale,
                ratio_error=ratio_error, pde_residual_covariance_error=residual)


def shape():
    def boundary(r):
        t = H*r
        return (1-1/t+(1+1/t)*np.exp(-2*t))/(2*H**2)
    def inside(r):
        x = H*r
        sc = np.sinh(x)/x if x else 1.
        return (1-(1+H*R)*np.exp(-H*R)*sc)/H**2
    def external(distance):
        x=H*R
        return (x*np.cosh(x)-np.sinh(x))*np.exp(-H*distance)/(H**3*distance)
    jr = quad(lambda r:4*np.pi*r*r*inside(r),0,R,epsabs=1e-12)[0]
    volume = 4*np.pi*R**3/3
    perim = volume/H**2-jr
    k = EPS**2*perim-EPS*(1-B)*volume
    rs = brentq(lambda r:boundary(r)-B/EPS,.01,20,xtol=1e-14)
    diffs = []
    for d in (2.1*R,3*R,4*R):
        # On one component the self-field is constant. The other component
        # contributes different values at the facing and farthest points.
        near = boundary(R)+external(d-R)
        far = boundary(R)+external(d+R)
        assert near > far
        diffs.append(dict(center_spacing=d,near=near,far=far,difference=near-far))
    assert abs(k-calc(W,"vac")["F"])<1e-10 and abs(rs-R)<1e-10
    return dict(radius_from_boundary=rs, boundary_potential=boundary(R), target=B/EPS,
                K_geometry=k, yukawa_perimeter=perim, double_integral=jr, two_balls=diffs)


def growth():
    g=EPS/((H+1/R)*B)
    def mismatch(s,outer_radius,tol):
        a=s*s
        coupling=2*W*s
        # The regular inner y=r*(u,v) is sinh(S*r) applied to a constant vector.
        z=np.sqrt(H**2+a+1j*coupling)
        value=z/np.tanh(z*R)
        inner=np.array([[value.real,-value.imag],[value.imag,value.real]])
        asym=np.array([[H**2+a,-coupling],[coupling,a]])
        decay=np.real_if_close(sqrtm(asym))
        if np.iscomplexobj(decay):
            raise ValueError("non-real stable matrix square root")
        def ode(r,flat):
            y=flat.reshape(2,2)
            f=BG-B*R/r*np.exp(-H*(r-R))
            m=asym.copy()
            m[1,1]+=H**2-EPS/f
            return (m-y@y).ravel()
        result=solve_ivp(ode,(outer_radius,R),(-decay).ravel(),method="DOP853",rtol=tol,atol=tol*.05)
        if not result.success:
            raise RuntimeError(result.message)
        return inner-result.y[:,-1].reshape(2,2)-np.diag([g,0.])
    rows=[]
    for L,tol in [(18.,1e-9),(30.,1e-10),(48.,1e-11)]:
        sec=lambda s:np.linalg.det(mismatch(s,L,tol))
        bracket=(.20,.38)
        left,right=map(sec,bracket)
        assert left*right<0
        root=brentq(sec,*bracket,xtol=3e-14)
        residual=np.linalg.svd(mismatch(root,L,tol),compute_uv=False)[-1]
        rows.append(dict(L=L,rtol=tol,s=root,det_bracket=[left,right],sigma_min=residual))
    kappa=brentq(lambda k:k*(1+1/np.tanh(k*R))-g,.1,2.)
    lam=H**2-kappa**2
    assert lam<0 and rows[-1]["s"]<np.sqrt(-lam)
    assert abs(rows[-1]["s"]-.3285507873)<1e-7 and abs(rows[-1]["s"]-rows[-2]["s"])<1e-8
    return dict(g=g,Lplus_lowest=lam,upper_growth_bound=np.sqrt(-lam),rows=rows)


def main():
    vac=calc(W,"vac")
    ball=calc(np.sqrt(2-EPS-W*W),"ball")
    ratio=ball["F"]/vac["F"]
    assert abs(ratio-B**-2.5)<1e-11 and abs(ball["G"]/vac["G"]-ratio)<1e-10
    data=dict(source=os.getenv("GITHUB_SHA"),omega=W,B=B,
              spherical=dict(hole_K=vac["F"],ball_K=ball["F"],ratio=ratio,
                             G_ratio=ball["G"]/vac["G"],expected=B**-2.5,ball_E_over_Q=ball["EQ"]),
              off_shell=[nonradial(d) for d in (1,2,3)],geometry=shape(),growth=growth())
    out=ROOT/"output"
    out.mkdir(exist_ok=True)
    (out/"stationary.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    print(json.dumps(data))

if __name__=="__main__":
    main()
