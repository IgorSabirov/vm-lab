"""Match the first half-power point, then verify it on the full CLASS spectrum."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from distributions import PROFILES
HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]/"MATCHED_DM_BBN_20261209"
os.environ.setdefault("GITHUB_WORKSPACE",str(HERE.parents[2]))
sys.path.insert(0,str(BASE))
import spectra

def calculate(profile, executable, out):
    out.mkdir(parents=True,exist_ok=True)
    ref={z:np.loadtxt(BASE/f"results/spectra/spectra_z{z}.csv",delimiter=",",skiprows=1).T
         for z in spectra.Z}
    k,cdm,_,_,fd,_=ref[0]
    target=spectra.crossing(k,fd)
    cdm_target=float(spectra.curve((k,cdm),np.array([target]))[0])
    I=profile.moments()
    np.testing.assert_allclose(I,profile.moments(224),rtol=4e-9)
    np.testing.assert_allclose(I[0],.4711475434501823,rtol=4e-9)
    ratio=I[1]/(7*np.pi**4/120)*(1.8030853547393915/I[0])**(4/3)
    mass=910.*ratio**.75
    coarse,fine=(20,38) if profile.family=="gamma" else (38,76)
    history=[]
    khalf_z={}
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        # CLASS x is y for Gamma and y/c for rational. Absolute phase-space
        # normalization is retained while c=2 and c=4 sample identical velocities.
        x=np.unique(np.r_[0.,np.geomspace(1e-7,.1,140),np.linspace(.1,50,2350),
                          np.geomspace(50,280,200)])
        y=profile.stretch*x
        f=profile.occupation(y)
        assert np.all((f>=0)&(f<=1))
        table=folder/"psd.dat"
        np.savetxt(table,np.c_[x,2*f/(2*np.pi)**3])
        np.savetxt(out/"psd.csv",np.c_[y,f],fmt="%.12g",delimiter=",",header="y,f_per_state",comments="")
        def run(m,bins,wide):
            start=time.monotonic()
            Q=profile.scale(m)
            params=dict(h=spectra.H,omega_b=spectra.OB,omega_cdm=1e-10,N_ur=spectra.NEFF,
                        T_cmb=spectra.TCMB,YHe=.245,A_s=spectra.AS,n_s=spectra.NS,output="mPk",
                        z_pk="6,3,0" if wide else "0",root=str(folder/"p_"),N_ncdm=1,m_ncdm=m,
                        T_ncdm=Q*profile.stretch/spectra.T0,omega_ncdm=spectra.OX-1.e-10,deg_ncdm=1,
                        ncdm_fluid_approximation=3,use_ncdm_psd_files=1,ncdm_psd_filenames=str(table),
                        ncdm_quadrature_strategy=1 if profile.family=="gamma" else 2,ncdm_N_momentum_bins=bins,
                        **{"P_k_max_h/Mpc":19 if wide else 6.8,"k_per_decade_for_pk":160})
            # Restrict only the k grid in root-finding. The final run checks the first crossing.
            if not wide: params["k_min_tau0"]=54500
            path=folder/"input.ini"
            path.write_text("".join(f"{key} = {v}\n" for key,v in params.items()))
            for old in folder.glob("p_*.dat"): old.unlink()
            result=subprocess.run([str(executable),str(path)],cwd=executable.parent,capture_output=True,text=True)
            if result.returncode: raise RuntimeError(result.stdout+result.stderr)
            if wide:
                powers={z:spectra.curve(np.loadtxt(next(folder.glob(f"*z{i}_pk.dat"))).T[:2],k)
                        for i,z in enumerate(spectra.Z,1)}
                half=spectra.crossing(k,powers[0]/cdm)
                at=float(spectra.curve((k,powers[0]),np.array([target]))[0])
            else:
                points=np.loadtxt(next(folder.glob("p_*pk.dat"))).T[:2]
                at=float(spectra.curve(points,np.array([target]))[0])
                powers,half=None,None
            loss=float(np.log(at/(.5*cdm_target)))
            entry=dict(m_eV=m,bins=bins,full_grid=wide,log_residual_at_target=loss,
                       k_half=half,seconds=time.monotonic()-start)
            history.append(entry)
            print(entry,flush=True)
            return loss,powers
        def tune(m,bins,goal):
            # Secant in log mass. Every proposed mass is evaluated by CLASS.
            logm=np.log(m)
            slope=1.6
            prev=None
            best=(np.inf, logm)
            for _ in range(10):
                loss,_=run(np.exp(logm),bins,False)
                best=min(best,(abs(loss),logm))
                if abs(loss)<goal: return np.exp(logm)
                if prev is not None:
                    slope=np.clip((loss-prev[1])/(logm-prev[0]),.6,3.)
                step=np.clip(loss/slope,-.32,.32)
                prev=(logm,loss)
                logm-=step
            if best[0]<.001: return np.exp(best[1])
            raise RuntimeError("mass fit failed")
        mass=tune(mass,coarse,.001)
        mass=tune(mass,fine,.00014)
        _,power=run(mass,fine,True)
        half=history[-1]["k_half"]
        if abs(half/target-1)>.00025:
            # Remove any full-grid interpolation offset using a full-grid secant.
            for _ in range(4):
                step=np.clip(np.log(target/half)/1.12,-.03,.03)
                mass*=np.exp(step)
                _,power=run(mass,fine,True)
                half=history[-1]["k_half"]
                if abs(half/target-1)<=.00025: break
            else: raise RuntimeError("full-grid half-power residual")
        # Independent higher momentum resolution at the selected mass.
        check,_=run(mass,2*fine,False)
        if abs(check)>.003: raise RuntimeError(f"momentum-resolution residual {check}")
    for z,pk in power.items():
        frac=pk/ref[z][1]
        khalf_z[z]=spectra.crossing(k,frac)
        np.savetxt(out/f"power_z{z}.csv",np.c_[k,pk,frac],fmt="%.11g",delimiter=",",
                   header="k_h_Mpc,P_Mpc_over_h_cubed,P_over_CDM",comments="")
    Q=profile.scale(mass)
    report=dict(family=profile.family,parameter=profile.parameter,m_eV=mass,Q_eV=Q,
                omega_x=spectra.OX,I2_I3_I4=I.tolist(),target=target,k_half=khalf_z,
                hot_density_over_FD=(Q/spectra.TX0)**4*I[1]/(7*np.pi**4/120),history=history)
    (out/"transfer.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    return report

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("profile",choices=PROFILES)
    ap.add_argument("class_bin",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    calculate(PROFILES[args.profile],args.class_bin.resolve(),args.out.resolve())
