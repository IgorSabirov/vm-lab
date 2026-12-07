"""Spherical Q-hole checks. M = v = 1, c = hbar = 1. Run: python sphere_audit.py > results.json"""
import json
import platform
import numpy as np
import scipy
from scipy import sparse
from scipy.integrate import quad, solve_bvp
from scipy.optimize import brentq
from scipy.sparse.linalg import spsolve

EPS = 1.5
W = 0.22331315034227964
H = np.sqrt(1 - W**2)   # inverse field length, distinct from Hubble rate
FC = EPS / H**2
B = FC - 1
X = brentq(lambda x: 1/np.tanh(x) - 1/x - B*(1+1/x), 1e-4, 50, xtol=1e-14)
R = X/H
GAMMA = EPS / (H*B*(1+1/X))
CENTER = X/np.sinh(X)

def exterior(r):
    x = H*r
    shift = -B*(X/x)*np.exp(X-x)
    return FC+shift, -H*shift*(1+1/x)

def profile(r):
    if r >= R:
        return exterior(r)
    x = H*r
    if x < 1.e-4:
        return CENTER*(1+x*x/6+x**4/120), H*CENTER*(x/3+x**3/30)
    return CENTER*np.sinh(x)/x, H*CENTER*(np.cosh(x)/x-np.sinh(x)/x**2)

def potential(f):
    return f*f if f <= 1 else f*f-2*EPS*f+2*EPS

def matter(f, fp):
    kin = (W*f)**2
    grad = fp**2
    v = potential(f)
    return np.array([kin+grad+v,kin+grad-v,kin-grad-v,2*W*f*f])

BG = matter(FC,0.)

def excess_integrand(r, index):
    f,fp = profile(r)
    return 4*np.pi*r*r*(matter(f,fp)[index]-BG[index])

def excess(r, index=0):
    edges = [0., R, r] if r > R else [0.,r]
    return sum(quad(excess_integrand,a,b,args=(index,),epsabs=1e-9,epsrel=1e-11)[0]
               for a,b in zip(edges[:-1],edges[1:]))

def profile_checks():
    def contrast(r):
        return matter(*profile(r))[0]-BG[0]
    r1 = brentq(contrast,0,R)
    r2 = brentq(contrast,R,2*R)
    central = matter(CENTER,0.)
    return dict(R=R, fp_R=EPS/GAMMA, gamma=GAMMA, fc=FC, central_f=CENTER,
                background=BG.tolist(), center=central.tolist(),
                central_relative_deficit=1-central[0]/BG[0],
                background_p_over_rho=BG[1]/BG[0], active_bg=BG[0]+3*BG[1],
                active_center=central[0]+3*central[1], shell_roots=[r1,r2],
                shell_peak_at_join=contrast(R), mass_at_shell_roots=[excess(r1),excess(r2)],
                mass_at_R=excess(R), energy_excess=excess(np.inf), charge_excess=excess(np.inf,3))

def mesh_root(n_inner, outer, stiffness_rule='trapezoid', coupling=2.):
    n_outer = int(np.ceil((outer-R)/(R/n_inner)))
    r = np.r_[np.linspace(0,R,n_inner+1),np.linspace(R,outer,n_outer+1)[1:]]
    left,right = r[:-1],r[1:]
    dr = right-left
    if stiffness_rule == 'trapezoid':
        g = (left**2+right**2)/(2*dr)
    else:
        assert stiffness_rule == 'exact'
        g = (left**2+left*right+right**2)/(3*dr)
    diag = np.r_[g,0.] + np.r_[0.,g]
    K = sparse.diags([-g[:-1],diag[:-1],-g[:-1]],[-1,0,1],format='csc')
    weights = np.zeros_like(r)
    phase = np.zeros_like(r)
    for t in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
        pts = left+t*dr
        v = np.full_like(pts,H*H)
        mask = pts>R
        v[mask] -= EPS/exterior(pts[mask])[0]
        for sl,shape in [(slice(None,-1),1-t),(slice(1,None),t)]:
            weight = 0.5*dr*pts**2*shape
            weights[sl] += weight
            phase[sl] += weight*v
    M = sparse.diags(weights[:-1],format='csc')
    A = K + H**2*M
    P = K + sparse.diags(phase[:-1],format='csc')
    b = np.zeros(2*(len(r)-1))
    b[n_inner] = 1.
    def secular(s):
        D = s*s*M
        C = coupling*W*s*M
        op = sparse.bmat([[A+D,-C],[C,P+D]],format='csc')
        return GAMMA*R**2*spsolve(op,b)[n_inner]-1.
    s = brentq(secular,0,0.9,xtol=2e-14)
    return dict(n=n_inner, L=outer, stiffness=stiffness_rule, coupling=coupling,
                s=s, secular_at_zero=secular(0.), secular_at_09=secular(.9))

def collocation(L,tol):
    # U=r*u and Z=r*v reduce the radial Laplacian to ordinary second derivatives.
    # Keep the join exact by mapping both intervals separately onto t in [0,1].
    def region(fields,phase,s):
        u,du,z,dz = fields
        return np.array([du,(H*H+s*s)*u-2*W*s*z,dz,(phase+s*s)*z+2*W*s*u])
    def ode(t,y,p):
        outside = R+t*(L-R)
        return np.vstack((R*region(y[:4],H*H,p[0]),
                          (L-R)*region(y[4:],H*H-EPS/exterior(outside)[0],p[0])))
    def bc(a,b,p):
        return np.array([a[0],a[2],b[0]-1,a[4]-b[0],a[6]-b[2],
                         a[5]-b[1]+GAMMA*b[0],a[7]-b[3],b[4],b[6]])
    t = np.linspace(0.,1.,180)
    ri = t*R
    distance = t*(L-R)
    ui = np.sinh(ri)/np.sinh(R)
    dui = np.cosh(ri)/np.sinh(R)
    ue = np.exp(-distance)
    guess = np.array([ui,dui,-.4*ui,-.4*dui,ue,-ue,-.4*ue,.4*ue])
    sol = solve_bvp(ode,bc,t,guess,p=[.329],tol=tol,max_nodes=16000)
    if not sol.success:
        raise RuntimeError(sol.message)
    s = sol.p[0]
    def charge_density(r):
        if r < R:
            y = sol.sol(r/R)[:4]
        else:
            y = sol.sol((r-R)/(L-R))[4:]
        return r*profile(r)[0]*(2*W*y[0]+s*y[2])  # d(delta Q)/dr divided by 8*pi
    def integrate(func):
        return sum(quad(func,a,b,epsabs=4e-10,epsrel=1e-10,limit=200)[0]
                   for a,b in ((0,R),(R,L)))
    return dict(L=L,tol=tol,s=s,nodes=len(sol.x),max_rms_residual=max(sol.rms_residuals),
                boundary_residual=max(abs(bc(sol.y[:,0],sol.y[:,-1],sol.p))),
                normalized_linear_charge=integrate(charge_density)/integrate(lambda r: abs(charge_density(r))))

def main():
    profile_data = profile_checks()
    fem = [mesh_root(n,50.) for n in (96,192,288,384,768)]
    supplied = [mesh_root(n,L) for n,L in ((96,40.),(192,50.),(288,55.),(384,60.))]
    domain = [mesh_root(192,L) for L in (35.,40.,60.)]
    exact = [mesh_root(n,50.,'exact') for n in (192,384,768)]
    uncoupled = mesh_root(288,55.,coupling=0.)
    # u inside is proportional to sinh(p*r)/r, outside to exp(-p*r)/r.
    p = brentq(lambda p: p*(1+1/np.tanh(p*R))-GAMMA,H,2*H)
    s0 = np.sqrt(p*p-H*H)
    bvp = [collocation(L,tol) for L,tol in ((35,2e-8),(50,2e-8),(75,2e-8),(75,2e-9))]
    estimated = fem[3]['s']+(fem[3]['s']-fem[2]['s'])/((384/288)**2-1)
    s = bvp[-1]['s']
    hub = np.sqrt(BG[0]/3)
    assert abs(estimated-s)<2e-7
    assert abs(bvp[-1]['s']-bvp[1]['s'])<2e-8
    assert abs(s-s0)>0.05 and abs(uncoupled['s']-s0)<2e-4
    assert abs(bvp[-1]['normalized_linear_charge'])<1e-7
    assert abs(profile_data['energy_excess']+30.58825285)<1e-7
    return dict(versions=[platform.python_version(),np.__version__,scipy.__version__],
                parameters=dict(epsilon=EPS,omega=W,M=1,v=1),
                profile=profile_data,fem_at_fixed_L=fem,fem_at_fixed_n=domain,
                fem_original_paired_grids=supplied,
                fem_exact_gradient=exact,uncoupled_fem=uncoupled,uncoupled_exact=s0,
                collocation=bvp,extrapolation_288_384=estimated,
                time_per_efold=1/s,H_over_M_per_sqrt_alpha=hub,
                alpha_at_HR_equal_one=1/(hub*R)**2, alpha_at_H_equal_s=(s/hub)**2,
                flat_growth_over_H_per_inverse_sqrt_alpha=s/hub)

if __name__ == '__main__':
    print(json.dumps(main(),indent=2,allow_nan=False))
