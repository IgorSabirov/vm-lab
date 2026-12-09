"""Independently recover the reported observables from raw solver outputs."""
import hashlib
import json
import os
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
SP=HERE/"results/spectra"
OUT=Path(os.environ["GITHUB_WORKSPACE"])/"results/bbn"
report=json.loads((OUT/"summary.json").read_text())
params=report["parameters"]
evidence={"raw_spectrum_checks":{}, "power_at_z0":{}, "raw_endpoint_checks":{}}
for line in (SP/"SHA256SUMS").read_text().splitlines():
    digest,name=line.split("  ",1)
    assert hashlib.sha256((SP/name).read_bytes()).hexdigest()==digest,name
for z in (0,3,6):
    k,c,f,w,*_=np.loadtxt(SP/f"spectra_z{z}.csv",delimiter=",",skiprows=1).T
    evidence["raw_spectrum_checks"][str(z)]={}
    for label,p in (("fermion",f),("wave",w)):
        ratio=p/c
        i=np.flatnonzero((ratio[:-1]>.5)&(ratio[1:]<=.5))[0]
        root=np.interp(.5,ratio[i:i+2][::-1],k[i:i+2][::-1])
        assert abs(root/params["half_power"][str(z)][label]-1)<1e-4
        evidence["raw_spectrum_checks"][str(z)][label]=root
    if z==0:
        for kval in (1.,5.,10.,15.):
            vals=[np.exp(np.interp(np.log(kval),np.log(k),np.log(p))) for p in (c,f,w)]
            evidence["power_at_z0"][str(kval)]={name:val for name,val in zip(("cdm","fermion","wave"),vals)}
for model in ("fermion","wave"):
    for acc,case in (("normal","common"),("tight","common_tight")):
        path=OUT/f"{model}_{acc}"/"cases"/case
        for engine in ("primat","linx"):
            with np.load(path/(engine+".npz")) as data:
                y=data["Y"][-1]
                np.testing.assert_allclose(y@[1,1,2,3,3,4,7,7],1.,atol=1e-7,rtol=0)
                obs=report["models"][model][acc][engine]
                np.testing.assert_allclose([4*y[5],y[2]/y[1]],[obs["Yp"],obs["D_H"]],rtol=1e-12)
                evidence["raw_endpoint_checks"][f"{model}/{acc}/{engine}"]=[float(4*y[5]),float(y[2]/y[1])]
with np.load(OUT/"fermion_tight/cases/common_tight/background.npz") as data:
    tx0=params["T_x0_eV"]*1e-6
    radiation=data["rho_X_MeV4"][0]/((7*np.pi**2/120)*(tx0/data["scale_factor"][0])**4)
    assert abs(radiation-1)<1e-5
with np.load(OUT/"wave_tight/cases/common_tight/background.npz") as data:
    assert abs(data["p_X_MeV4"][0]/data["rho_X_MeV4"][0]+1)<1e-12
xi=tx0/(2.7255*8.617333262e-11*(4/11)**(1/3))
hot=np.sqrt(1+7*xi**4/43)-1
at5=report["H_at_T_MeV"]["5"]
observed=at5["fermion"]/at5["wave"]-1
# Electron-mass, QED and neutrino reheating corrections shift the ideal-plasma limit.
assert abs(observed/hot-1)<.04
evidence["early_universe"]={"xi_to_ideal_neutrino_today":xi,"ideal_delta_Neff":xi**4,
                            "ideal_delta_H_over_H":hot,"measured_delta_H_over_H_at_5_MeV":observed}
(OUT/"raw_audit.json").write_text(json.dumps(evidence,indent=2,allow_nan=False)+"\n")
print(json.dumps(evidence,indent=2))
