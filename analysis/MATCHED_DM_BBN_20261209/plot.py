"""Rebuild the two-panel diagnostic from the archived CSV files."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root=Path(__file__).resolve().parent
results=root/"results"
k,pc,pf,pw,rf,rw=np.loadtxt(results/"spectra/spectra_z0.csv",delimiter=",",skiprows=1).T
temp,hf,hw,delta=np.loadtxt(results/"bbn/H_of_T.csv",delimiter=",",skiprows=1).T
half=json.loads((results/"spectra/summary.json").read_text())["half_power"]["0"]["fermion"]
with plt.rc_context({"font.size":10,"svg.fonttype":"none","svg.hashsalt":"matched-dm",
                     "axes.spines.right":False,"axes.spines.top":False}):
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9,3.55),layout="constrained")
    ax.semilogx(k,rf,color="#125574",ls="-",lw=2,label="Thermal fermion")
    ax.semilogx(k,rw,color="#924B22",ls="--",lw=2,label="Coherent scalar")
    ax.axhline(.5,lw=.8,ls=":",color=".45")
    ax.plot(half,.5,"o",color=".15",ms=4)
    ax.set(xlim=(.2,18),ylim=(-.025,1.05),xlabel=r"$k$  [$h$ Mpc$^{-1}$]",
           ylabel=r"$P_m/P_{\rm CDM}$",title="Linear total matter,  z = 0")
    ax.legend(loc="lower left",frameon=False)
    bx.semilogx(temp,1e4*delta,color="#125574",lw=2)
    bx.set(xlim=(temp.max(),temp.min()),xlabel=r"Photon temperature  [MeV]",
           ylabel=r"$10^4\,(H_{\rm F}/H_{\rm wave}-1)$",title="Expansion during nucleosynthesis")
    for axes in (ax,bx):
        axes.grid(axis="y",linewidth=.5,alpha=.35)
    fig.savefig(root/"matched_dm.svg",metadata={"Date":None})
