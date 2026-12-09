"""Recompute half modes and abundance differences from archived native outputs."""
import csv
import io
import json
from pathlib import Path
import sys
import tarfile

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.special import expit, gammaincinv
from math import pi

def crossing(grid,arr,level=0.5):
    idx=np.where((arr[1:]<=level)&(arr[:-1]>level))[0][0]
    interp=PchipInterpolator(np.log(grid),np.log(arr))
    return np.exp(brentq(lambda x:interp(x)-np.log(level),*np.log(grid[idx:idx+2])))

def audit(root,reference):
    with (root/"summary.csv").open() as stream:
        rows=list(csv.DictReader(stream))
    baseline=json.loads((reference/"native/summary.json").read_text())
    out=[]
    for row in rows:
        directory=root/row["profile"]
        fit=json.loads((directory/"transfer.json").read_text())
        fam,v=fit["family"],fit["parameter"]
        # Integrate in the original Bloch angle using the inverse CDF.
        def weight(t):
            return 2*expit(-2*np.sin(pi*t/2))
        def inv(t):
            return gammaincinv(v,t) if fam=="gamma" else v*(t/(1-t))**(1/3)
        for j in (0,1,2):
            value=quad(lambda t:weight(t)*inv(t)**j,0,1,epsabs=1.e-10,limit=200)[0]
            np.testing.assert_allclose(value,fit["I2_I3_I4"][j],rtol=3e-8)
        for z in (0,3,6):
            k,pk,t2=np.loadtxt(directory/f"power_z{z}.csv",skiprows=1,delimiter=",").T
            reference_power=np.loadtxt(reference/f"spectra/spectra_z{z}.csv",skiprows=1,delimiter=",").T[1]
            np.testing.assert_allclose(t2,pk/reference_power,rtol=3.e-10)
            half=crossing(k,t2)
            np.testing.assert_allclose(half,fit["k_half"][str(z)],rtol=3.e-10)
        with tarfile.open(directory/"histories.tar.gz") as tar:
            def data(name):
                return io.BytesIO(tar.extractfile("./"+name).read())
            pr=np.genfromtxt(data("results/output_tables.tsv"),names=True,delimiter="\t")
            with np.load(data("fermion_linx.npz")) as f:
                last=f["Y"][-1]
            with np.load(data("history.npz")) as f:
                H1=np.exp(PchipInterpolator(np.log(f["T_gamma_MeV"][::-1]),np.log(f["H_s_inv"][::-1]))(0.))
            yields={"primat":(4*pr["Y_He4"][-1],pr["Y_H2"][-1]/pr["Y_p"][-1]),
                    "linx":(4*last[5],last[2]/last[1])}
            for engine,pair in yields.items():
                for obs,val in zip(("Yp","D_H"),pair):
                    delta=val-baseline["models"]["fermion"][engine][obs]
                    np.testing.assert_allclose(delta,float(row[f"{engine}_{obs}_minus_FD"]),atol=2e-15,rtol=2e-8)
                    ratio=(val-baseline["models"]["wave"][engine][obs])/baseline["fermi_minus_wave"][engine][obs]
                    np.testing.assert_allclose(ratio,float(row[f"{engine}_{obs}_shift_ratio"]),rtol=1.e-8)
        out.append((row["profile"],fit["k_half"]["0"]/fit["target"]-1,
                    fit["history"][-1]["log_residual_at_target"],H1))
    print("profile,half_power_residual,high_resolution_log_power_residual,H_at_1_MeV")
    for record in out: print(*record,sep=",")

if __name__=="__main__":
    audit(Path(sys.argv[1]),Path(sys.argv[2]))
