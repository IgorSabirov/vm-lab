"""Run the pinned PRIMAT and LINX small-network operators on a common physical clock."""
import json
import os
from pathlib import Path
import shutil
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_laguerre

HERE = Path(__file__).resolve().parent
WS = Path(os.environ["GITHUB_WORKSPACE"])
PRIOR = WS / "prior/reproductions/BBN_COSMO_20261120"
BRIDGE = WS / "prior/analysis/PRIMAT_LINX_BBN_BRIDGE_20261117"
BASELINE = PRIOR / "results/44719756079/cases/baseline"
sys.path[:0] = [str(PRIOR/"runtime"), str(BRIDGE)]
import science
import resume

DEST = WS / "results/bbn"
HBAR = 6.582119569e-16
MPL_EV = 2.43532346e27


def background(pair, params, model, relic_quadrature=None):
    c, jp = pair.c, pair.jp
    if relic_quadrature is None:
        q, w = roots_laguerre(80)
        weights = w*q**2/(1+np.exp(-q))/np.pi**2
    else:
        q, weights = relic_quadrature
    mf = params["fermion_mass_eV"]*1e-6
    tx0 = params["T_x0_eV"]*1e-6
    mass = params["scalar_mass_eV"]
    rho_frozen = .5*(mass*params["phi_reduced_Mpl"]*MPL_EV*1e-12)**2
    rhob0 = float(c.rhocOverh2*c.Omegabh2)
    scalar = model == "wave"

    def component(a, field, velocity):
        if scalar:
            return rho_frozen*(field**2+velocity**2),rho_frozen*(velocity**2-field**2)
        tx = tx0/a
        energy = np.hypot(q,mf/tx)
        return tx**4*(weights@energy),tx**4/3*(weights@(q**2/energy))

    @pair.jax.jit
    def plasma(tg,tn,rho):
        # The upstream RHS reads the instantaneous extra density when the two
        # log-scale factors are equal. Its EM and neutrino collision terms remain active.
        def active(_):
            return jp.stack(pair.bg_model.dY(0.,(0.,tg,tn),(0.,rho,c.me)))
        def after_annihilation(_):
            # The LINX QED pressure tables end at 5 keV. At 7 keV,
            # m_e/T > 72; free photons and neutrinos redshift adiabatically.
            h=pair.th.Hubble(np.pi**2/15*tg**4+3*7*np.pi**2/120*tn**4+rho)
            return jp.stack((h,-tg*h,-tn*h))
        return pair.jax.lax.cond(tg>.007,active,after_annihilation,operand=None)

    Tstart = 10.
    a0 = float(c.T0CMB)/Tstart*(4/11)**(1/3)
    for attempt in range(5):
        def rates(u, y):
            t,tg,tn,f,v = y
            a=a0*np.exp(u)
            rx,_=component(a,f,v)
            h,dtg,dtn=np.asarray(plasma(tg,tn,rx+rhob0/a**3))
            if not np.isfinite([h,dtg,dtn]).all(): raise ValueError((model,u,tg,tn,rx,h,dtg,dtn))
            ratio=mass/(h*HBAR) if scalar else 0.
            return [1/h,dtg/h,dtn/h,ratio*v,-3*v-ratio*f]
        initial = [0.,Tstart,Tstart,1.,0.]
        initial[0]=.5*rates(0,initial)[0]
        sol=solve_ivp(rates,(0.,8.85),initial,method="Radau",rtol=1e-9,
                      atol=[1e-11,1e-12,1e-12,1e-13,1e-14],dense_output=True)
        if not sol.success: raise RuntimeError(sol.message)
        scale=float(c.T0CMB)/(a0*np.exp(sol.t[-1])*sol.y[1,-1])
        print(model,"scale normalization",attempt,scale-1,flush=True)
        # Final rescaling enforces a(T_end)*T_end=T0. Its residual
        # changes the dark density by <= 4 times this fractional bound.
        if abs(scale-1)<2e-7:
            a0*=scale
            break
        a0*=scale
    else: raise RuntimeError("a=1 normalization failed")
    def sample(n):
        u=np.linspace(0.,sol.t[-1],n)
        t,tg,tn,f,v=sol.sol(u)
        a=a0*np.exp(u)
        rx,px=np.array([component(*args) for args in zip(a,f,v)]).T
        h=np.array(pair.jax.vmap(plasma)(jp.array(tg),jp.array(tn),jp.array(rx+rhob0/a**3)))[:,0]
        if not ((np.diff(t)>0).all() and (np.diff(tg)<0).all() and np.all(h>0)):
            raise ValueError("nonmonotone physical clock")
        return dict(time_s=t,scale_factor=a,H_s_inv=h,T_gamma_MeV=tg,T_nu_MeV=tn,
                    rho_X_MeV4=rx,p_X_MeV4=px,n_b_cm3=pair.rho0/a**3/1.66053906660e-24)
    return sample


def interp_temperature(T, history, key):
    x=np.log(history["T_gamma_MeV"][::-1])
    return np.exp(PchipInterpolator(x,np.log(history[key][::-1]),extrapolate=False)(np.log(T)))


def case(pair, model, history, tight):
    jp,c=pair.jp,pair.c
    root=DEST/(model+("_tight" if tight else "_normal"))
    seed=root/"cases/baseline"
    name="common_tight" if tight else "common"
    work=root/"cases"/name
    seed.mkdir(parents=True)
    work.mkdir()
    resume.OUT=root
    doc=json.loads((BASELINE/"canonical.json").read_text())
    doc["history"]={k:v.tolist() for k,v in history.items() if k not in ("rho_X_MeV4","p_X_MeV4")}
    doc["provenance"].update(history_sha256=science.json_digest(doc["history"]),
                             producer="Decoupled FD integral or coherent quadratic scalar with LINX plasma")
    science.dump(work/"canonical.json",doc)
    shutil.copyfile(BASELINE/"rate_parameters.npz",work/"rate_parameters.npz")
    tg,tn=history["T_gamma_MeV"],history["T_nu_MeV"]
    weak=pair.model.weak_rates(jp.asarray([tg,tn]),T_start=c.T_start,T_end=c.T_end,
                               sampling_nTOp=300 if tight else 150,me=c.me,xi_nu=0.)
    tw,fw,bw=(np.asarray(arr)[::-1] for arr in weak)
    neff=3*(tn[-1]/tg[-1])**4*(11/4)**(4/3)
    np.savez_compressed(work/"plasma.npz",weak_T_MeV=tw,n_to_p_s_inv=fw/float(c.tau_n),
                        p_to_n_s_inv=bw/float(c.tau_n),Neff=[neff])
    np.savez_compressed(work/"background.npz",**history)
    ast=float(interp_temperature(c.T_start,history,"scale_factor"))
    times=np.geomspace(*interp_temperature([c.T_start,c.T_end],history,"time_s"),384)
    yn=bw[-1]/(bw[-1]+fw[-1])
    eta=pair.th.nB(ast,eta_fac=1.)/pair.th.n_massless_BE(c.T_start,0.,2.)
    others=np.asarray(pair.model.YNSE(yn,1-yn,c.T_start,eta,c.me))[2:8]
    y0=np.r_[yn,1-yn,others]
    np.savez_compressed(seed/"linx.npz",time_s=times,Y=y0[None,:])
    result=resume.solve(pair,name)
    if not result["control_pass"]: raise ValueError(result)
    print(model,name,result["linx"],result["primat"],flush=True)
    return result


def main():
    started=time.monotonic()
    DEST.mkdir(parents=True,exist_ok=True)
    params=json.loads((HERE/"results/spectra/summary.json").read_text())
    science.ROOT=BRIDGE
    pair=science.Pair()
    assert np.isclose(params["omega_b"],float(pair.c.Omegabh2),rtol=1e-10)
    results={}
    clocks={}
    for model in ("fermion","wave"):
        sample=background(pair,params,model)
        results[model]={}
        for tight in (False,True):
            h=sample(2049 if tight else 1025)
            results[model]["tight" if tight else "normal"]=case(pair,model,h,tight)
        clocks[model]=h
    temps=np.geomspace(.0052,8.61,400)
    hp=[interp_temperature(temps,clocks[m],"H_s_inv") for m in ("fermion","wave")]
    np.savetxt(DEST/"H_of_T.csv",np.c_[temps,*hp,hp[0]/hp[1]-1],delimiter=",",comments="",
               header="T_gamma_MeV,H_fermion_s_inv,H_wave_s_inv,Hfermion_over_Hwave_minus_one")
    delta={acc:{engine:{obs:results["fermion"][acc][engine][obs]-results["wave"][acc][engine][obs]
                        for obs in ("Yp","D_H")} for engine in ("linx","primat")} for acc in ("normal","tight")}
    diag={key:max(abs(delta[a][e][key]/delta["tight"]["linx"][key]-1)
                  for a in delta for e in delta[a]) for key in ("Yp","D_H")}
    checks={str(t):{m:float(interp_temperature(t,clocks[m],"H_s_inv")) for m in clocks}
            for t in (5,1,.1,.01)}
    report=dict(parameters=params,models=results,fermi_minus_wave=delta,H_at_T_MeV=checks,
                maximum_relative_spread_of_differentials=diag,elapsed_seconds=time.monotonic()-started,
                numerically_resolved=all(v<.1 for v in diag.values()))
    science.dump(DEST/"summary.json",report)
    print(json.dumps({k:report[k] for k in ("fermi_minus_wave","maximum_relative_spread_of_differentials")},indent=2))
    if not report["numerically_resolved"]: raise RuntimeError("paired differential unresolved at 10%")
if __name__=="__main__":
    main()
