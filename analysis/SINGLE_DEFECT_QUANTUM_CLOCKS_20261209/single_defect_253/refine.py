"""Resolve the late, nearly neutral phase response on two finer grids."""
import csv
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import numpy as np
from run import call, events, measure, OUT, EPS, WORKERS

def one(spec):
    d, dx, smooth=spec
    prefix=f"d{d:g}_x{dx:g}_s{smooth:g}"
    cap=24 if d==.47 else 16
    f=call("scan",d,dx,smooth,cap,0,"scan_"+prefix)
    a=np.genfromtxt(f,names=True,delimiter=",")
    ev=events(a)
    print(prefix,ev,a["mean_density"].max(),flush=True)
    return spec,prefix,ev

if __name__ == "__main__":
    specs=[(d,dx,0.) for d,dx in product([.39,.43],[.005,.0025])]+[(.47,.005,0.)]
    with ThreadPoolExecutor(WORKERS) as pool:
        tasks=[]
        for spec,prefix,evt in pool.map(one,specs):
            depth,dx,smooth=spec
            if depth==.47:continue
            for e,t in {"initial":0.,**evt}.items():
                tasks.append((spec,prefix,e,t,EPS,0,24))
        with (OUT/"refined.csv").open("w",newline="") as f:
            writer=None
            for result in pool.map(measure,tasks):
                if writer is None:
                    writer=csv.DictWriter(f,fieldnames=result);writer.writeheader()
                writer.writerow(result);f.flush()
