"""Audit the entire visibility curve, including maxima outside the donor's H window."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main(work, parent):
    roots = {"old_v3": parent/"twin_fine"}
    meta = json.loads((work/"summary.json").read_text())
    roots.update({name:work/name for name in meta["comparisons"]})
    old = json.loads((parent/"summary.json").read_text())
    arrays, details = {}, {}
    fig, (left,right) = plt.subplots(1,2,figsize=(10.2,4.0),layout="constrained")
    colors = {"r01":"#137e7a", "r05":"#3c64a4", "r10":"#ab4628"}
    for name, folder in roots.items():
        path, = (folder/"output").glob("*thermodynamics.dat")
        z, eta, xe, g = np.loadtxt(path, usecols=(0,1,10,13)).T
        if not (np.isfinite(g).all() and (g>=0).all() and (np.diff(eta)<0).all()):
            raise ValueError(f"{name}: invalid visibility history")
        i = int(g.argmax())
        normal = float(np.trapezoid(g[::-1],eta[::-1]))
        local = np.flatnonzero((g[1:-1]>=g[:-2]) & (g[1:-1]>g[2:]) & (g[1:-1]>.01*g[i])) + 1
        if name == "old_v3":
            logged = old["cases"]["twin_fine"]["z_twin_visibility_max"]
        else:
            logged = meta["cases"][name]["z_visibility_reported_by_solver"]
        details[name] = dict(z_log=logged,z_grid_peak=float(z[i]), g_max_Mpc_inv=float(g[i]),
                             xe_at_grid_peak=float(xe[i]), integrated_g_deta=normal,
                             local_peaks_above_1pct_z=z[local].tolist())
        if name=="old_v3" or name.endswith("_fine"):
            arrays[name+"_z"] = z.copy()
            arrays[name+"_g"] = g.copy()
        if not name.endswith("_fine"):
            continue
        key = name.split("_")[0]
        color = colors[key]
        label=f"{int(key[1:])}%"
        left.plot(z/1000,g,color=color,label=label,lw=1.6)
        left.plot(z[i]/1000,g[i],"o",ms=4,color=color)
        if key=="r01":
            left.plot(logged/1000,np.interp(logged,z,g),"x",color="#191919",ms=8,label="лог при 1%")
        pk, = (folder/"output").glob("*pk.dat")
        ck, = (work/"free_fine"/"output").glob("*pk.dat")
        k,p=np.loadtxt(pk).T
        k0,p0=np.loadtxt(ck).T
        keep=(k>=max(.01,k0[0])) & (k<=min(1.0,k0[-1]))
        right.semilogx(k[keep],100*np.expm1(np.log(p[keep])-np.interp(np.log(k[keep]),np.log(k0),np.log(p0))),
                       color=color,label=label,lw=1.6)
    left.set(xlim=(0,78),ylim=(0,None),xlabel="Красное смещение z / 1000",ylabel="Зеркальная видность, Мпк⁻¹")
    right.set(xlim=(.01,1),xlabel="k, h/Мпк",ylabel="100 × (P / P свободной радиации − 1), %")
    right.axhline(0,color=".55",lw=.8)
    for ax in (left,right):
        ax.grid(axis="y",alpha=.22)
        ax.legend(frameon=False,fontsize=9)
    fig.savefig(work/"visibility_spectra.png",dpi=165)
    np.savez_compressed(work/"visibility.npz",**arrays)
    (work/"visibility.json").write_text(json.dumps(details,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    p.add_argument("parent",type=Path)
    a=p.parse_args()
    main(a.work,a.parent)
