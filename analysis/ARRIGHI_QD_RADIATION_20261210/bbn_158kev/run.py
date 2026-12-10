"""Conservative instantaneous X -> free DR conversion, LINX background and two BBN solvers."""
import argparse
import json
import os
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
import jax
jax.config.update("jax_enable_x64", True)
if os.environ.get("JAX_COMPILATION_CACHE_DIR"):
    jax.config.update("jax_persistent_cache_min_compile_time_secs", 0.)
import jax.numpy as jnp
from linx import const, thermo
from linx.abundances import AbundanceModel
from linx.background import BackgroundModel
from linx.nuclear import NuclearRates
from primat import network_builder

T_RELEASE = .158
C_NU = (7/8)*(4/11)**(4/3)
R_WORD = {"A": 19/144, "B": 5/36, "control": 0.}
RHO_G_STAR = np.pi**2/15*T_RELEASE**4
T_START = float(const.T_start)
T_END = float(const.T_end)
X_STAR = np.log(T_START/T_RELEASE)
X_END = np.log(T_START/T_END)
bg = BackgroundModel()
abund = AbundanceModel(NuclearRates(nuclear_net="key_PRIMAT_2023", interp_type="linear"))


@jax.jit
def rhs(x, y, x_ref, dr_ref, lna_ref, power):
    # Integrate in x=ln(T_start/T_gamma); y=(ln a, ln(T_nu/T_gamma), time_s).
    lna, log_ratio, t = y
    temp = T_START*jnp.exp(-x)
    tn = temp*jnp.exp(log_ratio)
    rx = x_ref*jnp.exp(-power*(lna-lna_ref))
    dr = dr_ref*jnp.exp(-4*(lna-lna_ref))
    # Equal reference and current ln(a) supplies the instantaneous density
    # to the native LINX thermal RHS; the two components redshift above.
    H, dT, dTn = bg.dY(t, (lna,temp,tn), (lna,rx+dr,const.me))
    dt_dx = -temp/dT
    return jnp.array([H*dt_dx, 1+dt_dx*dTn/tn, dt_dx])


def segment(x0, x1, y0, rx, dr, lref, power):
    args = tuple(map(np.float64, (rx,dr,lref,power)))
    def fun(x,y):
        values = np.asarray(rhs(x,y,*args),dtype=float)
        if not np.all(np.isfinite(values)):
            raise FloatingPointError((x,y,args,values))
        return values
    sol = solve_ivp(fun,(x0,x1),y0,method="DOP853",first_step=1e-4,rtol=2e-8,
                    atol=[2e-10,2e-11,2e-10],dense_output=True,max_step=.09)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol


def pre_release(amount, power):
    # Use the fixed LINX hot-start time convention; absolute offset cancels from rates.
    state = np.array([0.,0.,(1.5/T_START*10.75**(-.25))**2])
    def at_star(r0):
        return segment(0.,X_STAR,state,r0,0.,0.,power)
    if amount==0:
        return at_star(0.),0.
    # Shooting: the density at the event fixes the initial comoving X content.
    # The photon heating before 158 keV changes weakly with the trial density.
    logr = np.log(amount*RHO_G_STAR)+power*(X_STAR+.12)
    for trial in range(8):
        r0=np.exp(logr)
        sol=at_star(r0)
        error=logr-power*sol.y[0,-1]-np.log(amount*RHO_G_STAR)
        print(f"pre-release shooting step {trial+1}: relative log residual {error:.3g}",flush=True)
        if abs(error)<2e-7:
            break
        logr-=error
    else:
        raise RuntimeError("Pre-release energy density did not converge.")
    return sol,r0


def history(pre, r0, amount, w, fraction, n, external=False):
    power = 3*(1+w)
    assert (external and amount == 0) or amount >= fraction
    state = pre.y[:,-1]
    rem = 0. if external else (amount-fraction)*RHO_G_STAR
    dr0 = fraction*RHO_G_STAR
    np.testing.assert_allclose(rem+dr0,(fraction if external else amount)*RHO_G_STAR,rtol=1e-14)
    post = segment(X_STAR,X_END,state,rem,dr0,state[0],power)
    before = np.linspace(0.,X_STAR,n//2+1)
    after = np.linspace(X_STAR,X_END,n//2+1)[1:]
    x = np.r_[before,after]
    lna, logratio, t = np.column_stack([pre.sol(before),post.sol(after)])
    temp = T_START*np.exp(-x)
    temp[0],temp[len(before)-1],temp[-1]=T_START,T_RELEASE,T_END
    tn = np.exp(logratio)*temp
    a = np.exp(lna-lna[-1])*float(const.T0CMB)/temp[-1]
    relative_a = np.exp(lna-state[0])
    # Select the post-release state at the event (one time and scale factor).
    pre_mask = x<X_STAR
    rx = np.where(pre_mask,r0*np.exp(-power*lna),rem*relative_a**(-power))
    dr = np.where(pre_mask,0.,dr0*relative_a**(-4))
    rg = np.pi**2/15*temp**4
    rn = 7/8*np.pi**2/15*tn**4
    rho_em = np.asarray(jax.jit(jax.vmap(thermo.rho_EM_std))(jnp.asarray(temp)))
    H = np.asarray(thermo.Hubble(rho_em+3*rn+rx+dr))
    assert np.all(np.diff(t)>0) and np.all(np.diff(a)>0) and np.all(np.isfinite(H))
    return dict(T_MeV=temp,T_nu_MeV=tn,a=a,t_s=t,H_s_inv=H,rho_gamma=rg,
                rho_one_nu=rn,rho_X=rx,rho_dr=dr,p_extra=w*rx+dr/3)


def run_case(name, data, w, out, archive, bridge):
    T,tn,a,t,H,rg,rn,rx,dr,p=(data[k] for k in ('T_MeV','T_nu_MeV','a','t_s',
        'H_s_inv','rho_gamma','rho_one_nu','rho_X','rho_dr','p_extra'))
    arr = lambda x:jnp.asarray(x)
    sol = abund(*map(arr,(rg,rn,rx+dr,p)),a_vec=arr(a),t_vec=arr(t),sampling_nTOp=150,
                rtol=2e-8,atol=2e-12,max_steps=16384,save_history=True)
    y0, yf = [np.asarray(sol.evaluate(v)) for v in (sol.t0,sol.t1)]
    tw,fw,bw = [np.asarray(v)[::-1] for v in abund.weak_rates(arr([T,tn]),T_start=const.T_start,
        T_end=const.T_end,sampling_nTOp=150,me=const.me,xi_nu=0.)]
    np.savetxt(out/(name+'_weak.csv'),np.column_stack((tw,fw/float(const.tau_n),bw/float(const.tau_n))),
               delimiter=',',header='T_MeV,n_to_p_s_inv,p_to_n_s_inv',comments='')
    plasma = dict(weak_T_MeV=tw,n_to_p_s_inv=fw/float(const.tau_n),p_to_n_s_inv=bw/float(const.tau_n),
        rho_b_g_cm3=float(const.ma*const.n0CMB*const.eta0*const.MeV4_to_gcmm3)/a**3)
    doc=json.loads((archive/'baseline/canonical.json').read_text())
    doc['history']=dict(time_s=t,scale_factor=a,T_gamma_MeV=T)
    with np.load(archive/'baseline/rate_parameters.npz') as rates:
        pr=bridge.integrate(network_builder,doc,plasma,rates['reverse_alpha_beta_gamma'],
                            [float(sol.t0),float(sol.t1)],y0)
    masses=np.array([1,1,2,3,3,4,7,7])
    assert np.min(yf)>=0 and abs(masses@yf-1)<1e-6
    lx=dict(Yp=float(4*yf[5]),D_H=float(yf[2]/yf[1]),steps=int(sol.stats['num_steps']))
    nact=3*rn[-1]/rg[-1]/C_NU
    ndr=dr[-1]/rg[-1]/C_NU
    nxrad=rx[-1]/rg[-1]/C_NU if w==1/3 else 0.
    star=int(np.argmin(abs(T-T_RELEASE)))
    result=dict(case=name,LINX=lx,PRIMAT=pr,N_active=nact,N_dr=ndr,N_X_rel=nxrad,
        N_eff_rad=nact+ndr+nxrad,H_at_release_s_inv=H[star],T_end_MeV=T[-1],
        time_at_release_s=t[star],rho_X_over_gamma_end=rx[-1]/rg[-1],
        H_s_inv={str(v):float(np.interp(v,T[::-1],H[::-1])) for v in [1.,.158,.1,.07,.05,.02]})
    np.savetxt(out/(name+'.csv'),np.stack(list(data.values()),axis=1),delimiter=',',
               header=','.join(data),comments='')
    (out/(name+'.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(name,json.dumps(result),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path,required=True)
    parser.add_argument('--bridge-dir',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--case',nargs='+',choices=['control','pulse','dust','radiation'],required=True)
    parser.add_argument('--grid',type=int,default=1024)
    args=parser.parse_args()
    sys.path.insert(0,str(args.bridge_dir.resolve()))
    import annni_bbn_bridge as bridge
    args.out.mkdir(exist_ok=True,parents=True)
    for case in args.case:
        dust=case=='dust'
        w=0. if dust else 1/3
        cached={}
        for lab in (['control'] if case=='control' else ['A','B']):
            R=R_WORD[lab]
            amount=0. if case in ('control','pulse') else 1.
            if amount not in cached:
                cached[amount]=pre_release(amount,3*(1+w))
            hist=history(*cached[amount],amount,w,R,args.grid,external=(case=='pulse'))
            run_case(case+'_'+lab,hist,w,args.out,args.archive,bridge)

if __name__=='__main__':
    main()
