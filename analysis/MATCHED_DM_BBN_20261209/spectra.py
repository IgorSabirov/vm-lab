"""Match linear total-matter half-power scales using pinned CLASS and AxiECAMB."""
import json
import os
from pathlib import Path
import re
import subprocess
import time

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

ROOT = Path(os.environ["GITHUB_WORKSPACE"])
OUT = ROOT / "results" / "spectra"
AX = ROOT / "vendor" / "ax"
CL = ROOT / "vendor" / "class"
H, OB, OX, TCMB, NS, AS = .6736, .02242, .12, 2.7255, .965, 2.1e-9
NEFF = 3.045
M_F_EV = 910.
Z = [6, 3, 0]
# CLASS evolves an FD distribution with physical momentum q*T_ncdm*T_gamma0.
# Solve the present number-density normalization in natural units (two spin states).
HBAR = 6.582119569e-16             # eV s
MPL = 2.43532346e27               # reduced Planck mass in eV
RHO100 = 3 * (HBAR * 1e5 / 3.085677581491367e22 * MPL)**2
T0 = 8.617333262e-5 * TCMB
TX0 = (OX * RHO100 / (M_F_EV * (1.5*1.202056903159594/np.pi**2)))**(1/3)


def write(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def execute(cmd, cwd, log):
    with log.open("w") as stream:
        subprocess.run(list(map(str, cmd)), cwd=cwd, stdout=stream, stderr=subprocess.STDOUT, check=True)


def class_spectra(label, warm, fine):
    folder = OUT / label
    folder.mkdir(exist_ok=True)
    params = dict(h=H, omega_b=OB, omega_cdm=1e-10 if warm else OX, N_ur=NEFF,
                  T_cmb=TCMB, YHe=.245, A_s=AS, n_s=NS, output="mPk",
                  z_pk="6,3,0", root=str(folder/"p_"), **{"P_k_max_h/Mpc":26,
                  "k_per_decade_for_pk":160 if fine else 80})
    if warm:
        params.update(N_ncdm=1,m_ncdm=M_F_EV,T_ncdm=TX0/T0,
                      omega_ncdm=OX-1e-10,deg_ncdm=1., ncdm_fluid_approximation=3)
    ini = folder/"input.ini"
    ini.write_text("".join(f"{k} = {v}\n" for k,v in params.items()))
    execute([CL/"class",ini],CL,folder/"stdout.log")
    return [np.loadtxt(next(folder.glob(f"*z{i}_pk.dat"))).T[:2] for i in (1,2,3)]


def wave_spectra(mass, label, fine, fraction=1.):
    folder = OUT / label
    folder.mkdir(exist_ok=True)
    settings = dict(output_root=str(folder/"p"), get_scalar_cls="F",get_vector_cls="F",
                    get_tensor_cls="F",get_transfer="T",do_lensing="F",do_nonlinear=0,
                    ombh2=OB,omch2=(1-fraction)*OX,omnuh2=0,hubble=100*H,
                    use_axfrac="T",omdah2=OX,axfrac=fraction,m_ax=f"{mass:.14e}",omk=0,
                    massless_neutrinos=NEFF,massive_neutrinos=0,helium_fraction=.245,temp_cmb=TCMB,
                    transfer_num_redshifts=3,transfer_high_precision="T",transfer_interp_matterpower="F",
                    transfer_kmax=26,transfer_k_per_logint=54 if fine else 32,
                    accuracy_boost=1.4 if fine else 1,feedback_level=1,
                    **{"scalar_amp(1)":AS,"scalar_spectral_index(1)":NS})
    for i,z in enumerate(Z,1):
        settings.update({f"transfer_redshift({i})":z,f"transfer_filename({i})":f"tr{i}.dat",
                         f"transfer_matterpower({i})":f"pk{i}.dat"})
    template=(AX/"params.ini").read_text().splitlines()
    lines=[]
    for line in template:
        key=line.partition("=")[0].strip()
        if key in settings:
            line=f"{key} = {settings.pop(key)}"
        lines.append(line)
    lines.extend(f"{k} = {v}" for k,v in settings.items())
    ini=folder/"input.ini"
    ini.write_text("\n".join(lines)+"\n")
    execute([AX/"camb",ini],AX,folder/"stdout.log")
    powers=[np.loadtxt(folder/f"p_pk{i}.dat").T[:2] for i in (1,2,3)]
    match=re.search(r"axion phi_ini/Mpl\s*=\s*([0-9.Ee+\-]+)",(folder/"stdout.log").read_text())
    return powers, float(match.group(1)) if match else None


def curve(pair, grid):
    k,p=pair
    if np.any(np.diff(k)<=0) or np.any(p<=0) or grid[0]<k[0] or grid[-1]>k[-1]:
        raise ValueError(f"invalid spectrum range {k.min()} .. {k.max()}")
    return np.exp(PchipInterpolator(np.log(k),np.log(p))(np.log(grid)))


def crossing(k, ratio):
    ix=np.flatnonzero((ratio[:-1]>.5)&(ratio[1:]<=.5))[0]
    spline=PchipInterpolator(np.log(k),np.log(ratio))
    return np.exp(brentq(lambda x:spline(x)-np.log(.5),*np.log(k[ix:ix+2])))


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    k=np.geomspace(.05,18,1200)
    start=time.monotonic()
    c0=class_spectra("cdm",False,False)
    ref=np.array([curve(p,k) for p in c0])
    f0=class_spectra("fermion",True,False)
    pf=np.array([curve(p,k) for p in f0])
    kf=crossing(k,pf[-1]/ref[-1])
    calibration=time.monotonic()-start
    write("calibration.json",dict(seconds=calibration,forecast_seconds=[calibration,200*calibration],
                                 scope="two baseline Boltzmann runs; wave tuning and grid refinement follow"))
    history=[]
    def evalmass(x,fine):
        label=("fine_" if fine else "")+f"wave_{x:.7f}"
        w,phi=wave_spectra(10**x,label,fine)
        p=np.array([curve(i,k) for i in w])
        ratio = p[-1]/ref[-1]
        # The bracket may extend above the tabulated k range. Its sign at
        # the target is sufficient to bracket the physical first crossing.
        kw = crossing(k,ratio) if np.any(ratio <= .5) else None
        history.append(dict(mass_eV=10**x,k_half=kw,fine=fine,phi_reduced_Mpl=phi))
        write("root_history.json",history)
        return np.log((kw if kw is not None else k[-1])/kf),p,phi
    x=brentq(lambda v:evalmass(v,False)[0],-23.35,-21.55,xtol=.0008)
    cf=class_spectra("cdm_fine",False,True)
    ff=class_spectra("fermion_fine",True,True)
    ref=np.array([curve(i,k) for i in cf])
    pf=np.array([curve(i,k) for i in ff])
    kf=crossing(k,pf[-1]/ref[-1])
    mismatch,pw,phi=evalmass(x,True)
    if abs(mismatch)>.001:
        x=brentq(lambda v:evalmass(v,True)[0],x-.08,x+.08,xtol=.00025)
        mismatch,pw,phi=evalmass(x,True)
    if abs(mismatch)>.002 or phi is None or phi<=0: raise ValueError((mismatch,phi))
    control,_=wave_spectra(10**x,"ax_code_cdm_control",True,.00001)
    control_ratio=curve(control[-1],k)/ref[-1]
    # Report cross-code baseline error on resolved scales around the crossing.
    region=(k>.1)&(k<1.25*kf)
    cdiff=float(np.max(np.abs(control_ratio[region]-1)))
    result=dict(h=H,omega_b=OB,omega_x=OX,fermion_mass_eV=M_F_EV,scalar_mass_eV=10**x,
                T_x0_eV=TX0,phi_reduced_Mpl=phi,k_units="h/Mpc",P_units="(Mpc/h)^3",
                ax_vs_class_cold_max_fractional_error=cdiff,matched_log_residual=float(mismatch),
                half_power={})
    for i,z in enumerate(Z):
        rf,rw=pf[i]/ref[i],pw[i]/ref[i]
        result["half_power"][str(z)]={"fermion":crossing(k,rf),"wave":crossing(k,rw)}
        np.savetxt(OUT/f"spectra_z{z}.csv",np.c_[k,ref[i],pf[i],pw[i],rf,rw],
                   header="k_h_Mpc,P_CDM,P_fermion,P_wave,Pfermion_over_PCDM,Pwave_over_PCDM",
                   comments="",delimiter=",")
    result["elapsed_seconds"]=time.monotonic()-start
    write("summary.json",result)
    print(json.dumps(result,indent=2),flush=True)
    if cdiff>.025: raise ValueError("cold Boltzmann controls disagree near the half mode")


if __name__=="__main__":
    main()
