"""Recompute the audit from the archived CLASS exports, or regenerate them."""
from pathlib import Path
import argparse
import hashlib
import json
import math
import os
import re
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
CASES = ("r01_fine", "r05_fine", "r10_fine")
FIELDS = ("tau", "a", "theta_idr", "theta_idm_dr", "delta_idr", "delta_idm_dr")
MODES = (0.0674, 0.1348)
RANGES = ((30000, 10000), (20000, 10000))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(binary, output):
    output.mkdir(parents=True, exist_ok=False)
    for case in CASES:
        for tight in (False, True):
            name = case + ("_tol" if tight else "")
            folder = output / name
            (folder / "output").mkdir(parents=True)
            ini = (HERE / "inputs" / (case + ".ini")).read_text()
            if tight:
                ini += "tol_perturb_integration = 0.000002\n"
            (folder / "probe.ini").write_text(ini)
            with (folder / "run.log").open("w") as log:
                subprocess.run([binary.resolve(), "probe.ini"], cwd=folder, stdout=log,
                               stderr=subprocess.STDOUT, env={**os.environ, "OMP_NUM_THREADS":"1"}, check=True)


def collect(directory, array_path, receipt_path):
    arrays, records = {}, {}
    for case in CASES:
        for suffix in ("", "_tol"):
            name = case + suffix
            folder = directory / name
            for index, k in enumerate(MODES):
                path, = (folder/"output").glob(f"*perturbations_k{index}_s.dat")
                with path.open() as stream:
                    mode = float(stream.readline().split(" = ")[1].split()[0])
                    columns = {s:int(i)-1 for i,s in re.findall(r"(\d+):([^\s]+)", stream.readline())}
                assert abs(mode-k)<1e-12
                rows = np.loadtxt(path, usecols=tuple(columns[x] for x in FIELDS))
                assert np.isfinite(rows).all() and (np.diff(rows[:,0])>=0).all()
                # Save native rows and adjacent brackets for the complete analysis interval.
                a=rows[:,1]
                i=np.searchsorted(a, 1/50001)-1
                j=np.searchsorted(a, 1/5001)+1
                assert 0<=i<j<=len(rows)
                key=f"{name}_k{index}"
                arrays[key]=rows[i:j]
                records[key]=dict(k_per_Mpc=k, native_file=path.name, native_rows=len(rows),
                                  native_sha256=sha(path), kept_rows=int(j-i), ini_sha256=sha(folder/"probe.ini"))
    np.savez_compressed(array_path, **arrays)
    receipt_path.write_text(json.dumps(dict(columns=FIELDS, files=records), indent=2)+"\n")


def continuity(rows, z_start, z_end):
    eta,a,tg,tb,dg,db = rows.T
    left,right = np.interp(1/(1+np.array([z_start,z_end])),a,eta)
    assert a[0]<1/(1+z_start)<1/(1+z_end)<a[-1]
    samples=np.r_[left,eta[(eta>left)&(eta<right)],right]
    velocity=tg-tb
    entropy=db-0.75*dg
    measured=np.interp(right,eta,entropy)-np.interp(left,eta,entropy)
    integrated=np.trapezoid(np.interp(samples,eta,velocity),samples)
    return dict(delta_S=measured, integral_W=integrated,
                relative_residual=abs(measured-integrated)/abs(measured), nodes=len(samples))


def chain_moments(dets, gamma):
    h=np.diag([0.,*dets,0.])+0.25*(np.eye(4,k=1)+np.eye(4,k=-1))
    eye=np.eye(4)
    generator=-1j*(np.kron(eye,h)-np.kron(h.T,eye))
    for j in range(4):
        p=np.diag(eye[j])
        generator+=gamma*(np.kron(p,p)-0.5*(np.kron(p,eye)+np.kron(eye,p)))
    sink=np.diag(eye[-1])
    generator-=0.5*(np.kron(sink,eye)+np.kron(eye,sink))
    pop=np.array([0,5,10,15])
    coh=np.setdiff1d(np.arange(16),pop)
    lpp=generator[np.ix_(pop,pop)]
    lpq=generator[np.ix_(pop,coh)]
    lqp=generator[np.ix_(coh,pop)]
    lqq=generator[np.ix_(coh,coh)]
    static=lpp+lpq@np.linalg.solve(-lqq,lqp)
    x=np.eye(16)[:,0]
    y=eye[:,0]
    full, projected=[], []
    for order in range(1,4):
        x=np.linalg.solve(-generator,x)
        y=np.linalg.solve(-static,y)
        full.append(float(math.factorial(order)*x[pop].sum().real))
        projected.append(float(math.factorial(order)*y.sum().real))
    return dict(full=full, zero_frequency=projected)


def analyse(archive):
    gamma=0.2583111776272543
    summary=dict(gamma=gamma, quantum={label:chain_moments(det,gamma)
                                      for label,det in [("36",(3,6)), ("63",(6,3))]})
    with np.load(archive) as data:
        summary["cosmology"]={key:{f"{a}_{b}":continuity(data[key],a,b) for a,b in RANGES}
                              for key in sorted(data)}
    return summary


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", nargs=2, type=Path, metavar=("CLASS_BINARY","NEW_OUTPUT"))
    parser.add_argument("--collect", type=Path, help="directory with the six solver runs")
    parser.add_argument("--arrays", type=Path, default=HERE/"native_columns.npz")
    parser.add_argument("--receipt", type=Path, default=HERE/"native_receipt.json")
    args=parser.parse_args()
    if args.run:
        generate(*args.run)
    if args.collect or args.run:
        collect(args.collect or args.run[1],args.arrays,args.receipt)
    print(json.dumps(analyse(args.arrays),indent=2,allow_nan=False))
