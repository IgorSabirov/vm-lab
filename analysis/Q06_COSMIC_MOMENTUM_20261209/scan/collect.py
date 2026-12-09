"""Aggregate completed runs and compare both independently fitted rational controls."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
from distributions import PROFILES

def collect(root):
    rows=[]
    for name in PROFILES:
        model=root/name
        fit=json.loads((model/"transfer.json").read_text())
        net=json.loads((model/"yields.json").read_text())
        row=dict(profile=name,m_eV=fit["m_eV"],Q_eV=fit["Q_eV"],k_half_z0=fit["k_half"]["0"],
                 hot_density_over_FD=fit["hot_density_over_FD"])
        if abs(row["k_half_z0"]/fit["target"]-1)>.00025: raise ValueError(name)
        for engine,obs in net.items():
            for isotope,details in obs.items():
                for label in ("value","minus_FD","minus_wave","shift_ratio"):
                    row[f"{engine}_{isotope}_{label}"]=details[label]
        rows.append(row)
    with (root/"summary.csv").open("w") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    groups={"gamma":[r for r in rows if r["profile"].startswith("g")],"all":rows}
    limits={}
    for name,group in groups.items():
        limits[name]={}
        for key in rows[0]:
            if key.endswith(("minus_FD","shift_ratio","minus_wave")):
                low=min(group,key=lambda r:r[key])
                high=max(group,key=lambda r:r[key])
                limits[name][key]=[{"value":r[key],"profile":r["profile"]} for r in (low,high)]
    c2,c4=rows[-2:]
    control=dict(mass_ratio=c4["m_eV"]/c2["m_eV"],exact_mass_ratio=2**.75,
                 halfmode_relative_difference=c4["k_half_z0"]/c2["k_half_z0"]-1)
    for engine in ("primat","linx"):
        for obs in ("Yp","D_H"):
            key=f"{engine}_{obs}_value"
            control[f"{engine}_{obs}_c4_minus_c2"]=c4[key]-c2[key]
    k,p2,_=np.loadtxt(root/"c2/power_z0.csv",skiprows=1,delimiter=",").T
    k4,p4,_=np.loadtxt(root/"c4/power_z0.csv",skiprows=1,delimiter=",").T
    np.testing.assert_array_equal(k,k4)
    control["max_abs_power_ratio_minus_one_z0"]=float(np.max(abs(p4/p2-1)))
    (root/"ranges.json").write_text(json.dumps(dict(ranges=limits,control=control),indent=2,allow_nan=False)+"\n")
    print(json.dumps(control,indent=2),flush=True)
    if abs(control["mass_ratio"]/2**.75-1)>.001: raise ValueError("control mass ratio")

if __name__=="__main__":
    collect(Path(sys.argv[1]))
