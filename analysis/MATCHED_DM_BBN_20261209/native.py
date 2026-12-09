"""Public entry points, with each package's own weak and nuclear rate handling."""
import json
import os
from pathlib import Path

import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jp
import numpy as np
from scipy.interpolate import PchipInterpolator
from linx import const as c
from linx.abundances import AbundanceModel
from linx.nuclear import NuclearRates
from primat.backend import run_bbn

HERE=Path(__file__).resolve().parent
INPUT=Path(os.environ["RUNNER_TEMP"])/"matched-raw-bbn"
OUT=Path(os.environ["GITHUB_WORKSPACE"])/"results/native"
OUT.mkdir(parents=True,exist_ok=True)

def solve_native(model, h, out, net):
    """Evaluate both native abundance networks on a supplied physical history."""
    tg,tn,a,t=h["T_gamma_MeV"],h["T_nu_MeV"],h["scale_factor"],h["time_s"]
    rx,px=h["rho_X_MeV4"],h["p_X_MeV4"]
    # The native PRIMAT plasma already supplies EM and active-neutrino densities.
    # Feed only the dark species plus the same baryon rest density. Above the
    # table the FD gas is ultrarelativistic and the misalignment field is frozen.
    x=np.log(tg[::-1])
    def tabulated(arr,hot_slope):
        spline=PchipInterpolator(x,np.log(arr[::-1]),extrapolate=False)
        def evaluate(T):
            u=np.log(np.maximum(T,1e-300))
            return np.exp(spline(np.clip(u,x[0],x[-1]))+np.maximum(0.,u-x[-1])*hot_slope)
        return evaluate
    baryon=tabulated(float(c.rhocOverh2*c.Omegabh2)/a**3,3.)
    dark=tabulated(rx,4. if model=="fermion" else 0.)
    def extra(T):
        return baryon(T)+dark(T)
    options=dict(network="small",Omegabh2=float(c.Omegabh2),tau_n=float(c.tau_n),
                 DeltaNeff=0.,T_end_MeV=float(c.T_end),numerical_precision=1e-8,
                 sampling_temperature_per_decade=1200,verbose=False,
                 output_time_evolution=True,output_background_evolution=True)
    pr=run_bbn(options,force_backend="python",extra_rho=[extra],progress=False)
    pobs={"Yp":float(pr["YPBBN"]),"D_H":float(pr["DoH"])}
    for key,value in pr.items():
        if isinstance(value,dict):
            arrays={k:np.asarray(v) for k,v in value.items()
                    if isinstance(v,(list,np.ndarray)) and np.asarray(v).dtype.kind in "fiu"}
            if arrays: np.savez_compressed(out/f"{model}_primat_{key}.npz",**arrays)
    print(model,"native PRIMAT",pobs,flush=True)
    # LINX's public abundance solver consumes the computed time and scale factor.
    rg=(np.pi**2/15)*tg**4
    rn=(7*np.pi**2/120)*tn**4
    sol=net(*map(jp.asarray,(rg,rn,rx,px)),a_vec=jp.asarray(a),t_vec=jp.asarray(t),
            sampling_nTOp=300,rtol=3e-9,atol=3e-13,max_steps=131072,save_history=True)
    times=np.geomspace(float(sol.t0),float(sol.t1),384)
    Y=np.asarray(jax.vmap(sol.evaluate)(jp.asarray(times))).T
    assert np.isfinite(Y).all()
    np.savez_compressed(out/f"{model}_linx.npz",time_s=times,Y=Y)
    lobs={"Yp":float(4*Y[-1,5]),"D_H":float(Y[-1,2]/Y[-1,1])}
    return {"primat":pobs,"linx":lobs}, options


def main():
    common=json.loads((HERE/"results/bbn/summary.json").read_text())
    net=AbundanceModel(NuclearRates(nuclear_net="key_PRIMAT_2023",interp_type="linear"))
    summary={}
    for model in ("fermion","wave"):
        with np.load(INPUT/f"{model}_tight/cases/common_tight/background.npz") as f:
            h={k:f[k].copy() for k in f.files}
        summary[model],options=solve_native(model,h,OUT,net)
        print(model,summary[model],flush=True)
        (OUT/"checkpoints.json").write_text(json.dumps(summary,indent=2)+"\n")
    delta={e:{v:summary["fermion"][e][v]-summary["wave"][e][v] for v in ("Yp","D_H")} for e in ("primat","linx")}
    spread={e:{v:delta[e][v]/common["fermi_minus_wave"]["tight"][e][v]-1 for v in delta[e]} for e in delta}
    report={"models":summary,"fermi_minus_wave":delta,"native_over_common_delta_minus_one":spread,
            "primat_options":options,"linx_network":"key_PRIMAT_2023",
            "primat_extra_density":"rho_X(T_gamma)+rho_b(T_gamma), tabulated thermal history; native NEVO plasma"}
    (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2),flush=True)


if __name__=="__main__":
    main()
