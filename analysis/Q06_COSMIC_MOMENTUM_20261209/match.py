"""Tune the specified closure with CLASS against the archived fine CDM spectrum."""
import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gammainc

from momentum import ring, scale, moments, occupation, RHO100, OMEGA, G, quadrature

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "MATCHED_DM_BBN_20261209"
os.environ.setdefault("GITHUB_WORKSPACE", str(HERE.parents[1]))
sys.path.insert(0, str(BASE))
import spectra

def main():
    p=argparse.ArgumentParser()
    p.add_argument("executable",type=Path)
    p.add_argument("--out",type=Path,default=HERE/"results")
    args=p.parse_args()
    exe=args.executable.resolve()
    args.out.mkdir(parents=True,exist_ok=True)
    refs={z:np.loadtxt(BASE/f"results/spectra/spectra_z{z}.csv",delimiter=",",skiprows=1).T
          for z in spectra.Z}
    k=refs[0][0]
    target=spectra.crossing(k,refs[0][4])
    history=[]
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp)
        table=folder/"distribution.dat"
        def run(mass,points,identity=False):
            y=np.linspace(0,60,points)
            f=1/(1+np.exp(y)) if identity else occupation(y)
            np.savetxt(table,np.c_[y,2*f/(2*np.pi)**3])
            Q=spectra.TX0 if identity else scale(mass)
            params=dict(h=spectra.H,omega_b=spectra.OB,omega_cdm=1e-10,N_ur=spectra.NEFF,
                        T_cmb=spectra.TCMB,YHe=.245,A_s=spectra.AS,n_s=spectra.NS,output="mPk",
                        z_pk="6,3,0",root=str(folder/"p_"),N_ncdm=1,m_ncdm=mass,T_ncdm=Q/spectra.T0,
                        omega_ncdm=OMEGA-1e-10,deg_ncdm=1,ncdm_fluid_approximation=3,
                        use_ncdm_psd_files=1,ncdm_psd_filenames=str(table),
                        **{"P_k_max_h/Mpc":26,"k_per_decade_for_pk":160})
            ini=folder/"input.ini"
            ini.write_text("".join(f"{key} = {v}\n" for key,v in params.items()))
            for path in folder.glob("p_*"):
                path.unlink()
            result=subprocess.run([str(exe),str(ini)],cwd=exe.parent,capture_output=True,text=True)
            if result.returncode:
                raise RuntimeError(result.stdout+result.stderr)
            power={}
            for i,z in enumerate(spectra.Z,1):
                raw=np.loadtxt(next(folder.glob(f"*z{i}_pk.dat"))).T[:2]
                power[z]=spectra.curve(raw,k)
            half=spectra.crossing(k,power[0]/refs[0][1])
            history.append(dict(m_eV=mass,points=points,fd_control=identity,k_half=half))
            print(history[-1],flush=True)
            return half,power
        null,_=run(910.,2401,True)
        if abs(null/target-1)>.001:
            raise ValueError("FD-file control failed")
        root=brentq(lambda m:run(m,1201)[0]-target,450.,1800.,xtol=.002)
        half,powers=run(root,2401)
        if abs(half/target-1)>.00025:
            raise ValueError("PSD resolution check failed")
    Q=scale(root)
    I=np.array(moments(96))
    nring=2/np.pi*quad(ring,0,np.pi)[0]
    y,w=quadrature()
    rho0=Q**3*(w @ np.hypot(root,Q*y))
    Tfd=spectra.TX0
    if not np.allclose(I,moments(160),rtol=1e-7,atol=0) or abs(I[0]-nring)>1e-8:
        raise ValueError("quadrature/number control failed")
    report=dict(beta=1,g=G,closure="Theta=pi*gammainc(3,q/Q), n_cell=g Q^3/(2 pi^2)",
                omega_x=OMEGA,m_eV=root,Q_eV=Q,ring_mean_occupation_per_cell=nring,
                I2_I3_I4=I.tolist(),n_comoving_eV3=Q**3*w.sum(),cell_density_eV3=G*Q**3/(2*np.pi**2),
                n_cm3=Q**3*w.sum()/(1.973269804e-5)**3,
                rho0_over_target=rho0/(OMEGA*RHO100),
                hot_rho_over_thermal_FD=(Q/Tfd)**4*I[1]/(7*np.pi**4/120),
                target_k_half=target,fd_file_control=null,k_half={},history=history)
    for z,pk in powers.items():
        report["k_half"][str(z)]=spectra.crossing(k,pk/refs[z][1])
        np.savetxt(args.out/f"power_z{z}.csv",np.c_[k,pk,pk/refs[z][1]],
                   fmt="%.11g",delimiter=",",header="k_h_Mpc,P_Mpc_over_h_cubed,P_over_CDM",comments="")
    y=np.linspace(0,40,401)
    np.savetxt(args.out/"occupation.csv",np.c_[y,Q*y,np.pi*gammainc(3,y),occupation(y)],
               fmt="%.12g",delimiter=",",header="y,q_eV,theta,f_per_state",comments="")
    (args.out/"momentum.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    main()
