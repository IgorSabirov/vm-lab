"""Run the fixed #253 seed family, branch each trajectory at the matching event."""
import csv
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
CENTER = 0.17811098955913032
EPS = .001
WORKERS = int(os.environ.get("WORKERS", 5))

def call(mode, depth, dx, smooth, t, eps, name, local=0, box=24):
    path = OUT / (name + ".csv")
    command = [str(ROOT/"probe"), mode, str(depth), str(dx), str(smooth), str(t),
               str(eps), str(path), str(CENTER), str(local), str(box)]
    subprocess.run(command, check=True)
    return path

def events(trace):
    t, d = trace["t"], trace["mean_density"] - 1
    up = np.flatnonzero((d[:-1] < 0) & (d[1:] >= 0))
    times = {f"up{i+1}":float(t[j] - d[j]*(t[j+1]-t[j])/(d[j+1]-d[j])) for i,j in enumerate(up[:2])}
    stable = trace["patch_max_error"] <= .01
    for j in range(40, len(t)):
        if np.all(stable[j-40:j+1]):
            times["one_unit_match"] = float(t[j])
            break
    return times

def scan(spec):
    depth, dx, smooth = spec
    prefix = f"d{depth:g}_x{dx:g}_s{smooth:g}"
    path = call("scan",depth,dx,smooth,24,0,"scan_"+prefix)
    trace = np.genfromtxt(path, names=True, delimiter=",")
    evt = events(trace)
    print("scan", prefix, evt, "peak", trace["mean_density"].max(),flush=True)
    return (spec, prefix, evt)

def measure(args):
    spec, prefix, event, t, amp, local, box = args
    depth, dx, smooth = spec
    name = f"probe_{prefix}_{event}_eps{amp:g}_axis{local}_L{box}"
    path = call("kick",depth,dx,smooth,t,amp,name,local,box)
    a = np.genfromtxt(path,names=True,delimiter=",")
    rs = {}
    for side,mask in [("both",a["s"]!=0),("inside",a["s"]<0),("outside",a["s"]>0)]:
        values = []
        for site in [0,1]:
            rows = [a[mask & (a["site"]==site) & (a["perturbation"]==z)] for z in [-1,0,1]]
            z = [r["re"]+1j*r["im"] for r in rows]
            # Relative to each preparation's own unforced trajectory. Same phase convention.
            phase = [np.angle(z[k]*z[1].conjugate()) for k in [0,2]]
            dphase = (phase[1]-phase[0])/(2*amp)
            dn = (rows[2]["n"]-rows[0]["n"])/(2*amp*rows[1]["bg_n"])
            values.append((np.sqrt(np.mean(dphase**2)),np.sqrt(np.mean(dn**2)),
                           np.sqrt(np.mean((phase[0]+phase[1])**2))/(2*amp)))
        for j,field in enumerate(["phase","density"]):
            rs[f"{field}_{side}_ratio"]=values[1][j]/values[0][j]
            rs[f"{field}_{side}_bg"]=values[0][j]
            rs[f"{field}_{side}_hole"]=values[1][j]
        rs[f"phase_{side}_even_rel"]=max(v[2]/v[0] for v in values)
    mark = a[a["site"]==1][0]
    result=dict(depth=depth,dx=dx,smooth=smooth,box=box,epsilon=amp,local_axis=local,event=event,time=t,
                **{key:float(mark[key]) for key in ["patch_mean","patch_error","q_ratio","rho_ratio"]},**rs)
    print(name,round(t,5), "phase",round(rs["phase_both_ratio"],6),"density",round(rs["density_both_ratio"],6),flush=True)
    return result

def main():
    from itertools import product
    specs=list(product([.39,.43,.47],[.04,.02,.01],[0.]))
    specs += [(d,.01,.01) for d in [.39,.43]]
    with ThreadPoolExecutor(WORKERS) as pool:
        scans=list(pool.map(scan,specs))
        tasks=[]
        for spec,prefix,ev in scans:
            depth, dx, smooth = spec
            for event,t in {"initial":0.,**ev}.items():
                if depth==.47 or (event=="one_unit_match" and t>21):continue
                tasks.append((spec,prefix,event,t,EPS,0,24))
                if dx==.01 and smooth==0 and event in ["initial","up1","up2","one_unit_match"]:
                    tasks += [(spec,prefix,event,t,EPS/2,0,24),(spec,prefix,event,t,EPS,1,24)]
                if dx==.01 and smooth==0 and event=="up1":
                    tasks.append((spec,prefix,event,t,EPS,0,32))
        with (OUT/"summary.csv").open("w",newline="") as f:
            writer=None
            for result in pool.map(measure,tasks):
                if writer is None:
                    writer=csv.DictWriter(f,fieldnames=result)
                    writer.writeheader()
                writer.writerow(result);f.flush()
    (OUT/"events.json").write_text(json.dumps({prefix:ev for _,prefix,ev in scans},indent=2))
if __name__ == "__main__": main()
