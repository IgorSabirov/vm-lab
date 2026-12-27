"""Cross-check only: tabulate the native LINX plasma functions, integrate a high-resolution temperature history."""
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run
from run import jax,jnp,thermo,const
from scipy.optimize import brentq
# With equal neutrino temperatures and zero chemical potentials, the collision integral
# is a linear combination of 1-r**9 and r**4*(1-r), r=T_nu/T_gamma.
def basis(r): return (1-r**9,r**4*(1-r))
def coeffs(x):
    T=run.T_START*jnp.exp(-x)
    def q(r):
        v=thermo.collision_terms_std(T,r*T,r*T,me=const.me)
        return (v[0]+2*v[1])/T**9
    return jnp.array([thermo.rho_EM_std(T)/T**4,thermo.rho_plus_p_EM_std(T)/T**4,
                      thermo.drho_EM_dT_g_std(T)/T**3,q(.5),q(.87),q(.73)])
f=jax.jit(jax.vmap(coeffs))
xx=np.linspace(0,run.X_END,4096)
zz=np.vstack([np.asarray(f(x)) for x in np.array_split(xx,32)])
fac=np.linalg.solve(np.array([basis(.5),basis(.87)]),zz[:,3:5].T).T
np.testing.assert_allclose(fac@basis(.73),zz[:,5],rtol=5e-12,atol=1e-25)
tab=CubicSpline(xx,np.c_[zz[:,:3],fac])
norm=float(thermo.Hubble(1.))
def fast_segment(x0,x1,y0,rx0,dr0,lref,n):
 def deriv(x,y):
    a,z,t=y; T=run.T_START*np.exp(-x); r=np.exp(z); a_rel=np.exp(lref-a)
    e,ep,de,q1,q2=tab(x)
    rn=(7*np.pi**2/40)*r**4
    rho=(e+rn)*T**4+rx0*a_rel**n+dr0*a_rel**4
    H=norm*np.sqrt(rho)
    Q=T**5*(q1*(-np.expm1(9*z))+q2*r**4*(-np.expm1(z)))
    dt=de/(3*H*ep+Q)
    return [H*dt,1+dt*(-H+Q/(4*rn)),dt]
 sol=solve_ivp(deriv,(x0,x1),y0,method='DOP853',rtol=5e-10,atol=[1e-12,1e-12,1e-12],first_step=1e-4,max_step=.012,dense_output=True)
 assert sol.success
 return sol
run.segment=fast_segment
out={}
for case,w,amount in [('control',1/3,0.),('pulse',1/3,0.),('radiation',1/3,1.),('dust',0.,1.)]:
 pre,r0=run.pre_release(amount,3*(1+w))
 for lab in (['control'] if case=='control' else ['A','B']):
    h=run.history(pre,r0,amount,w,run.R_WORD[lab],1024,external=case=='pulse')
    na=3*h['rho_one_nu'][-1]/h['rho_gamma'][-1]/run.C_NU
    nd=h['rho_dr'][-1]/h['rho_gamma'][-1]/run.C_NU
    nx=h['rho_X'][-1]/h['rho_gamma'][-1]/run.C_NU if w==1/3 else 0.
    name=case+'_'+lab
    out[name]=dict(Nactive=float(na),Ndr=float(nd),Ntotal=float(na+nd+nx),Hstar=float(h['H_s_inv'][512]))
    print(name,out[name],flush=True)
Path(__file__).with_name('tabulated.json').write_text(json.dumps(out,indent=2)+'\n')
