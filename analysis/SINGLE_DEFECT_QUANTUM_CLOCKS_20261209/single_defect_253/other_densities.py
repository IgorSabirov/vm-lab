"""On the published inner constituent, also match U(1) charge or local energy."""
import csv
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from run import OUT, EPS, call, measure

def get_tasks(dx):
    depth=.47; smooth=0.; spec=depth,dx,smooth
    prefix=f"alt_d{depth:g}_x{dx:g}_s0"
    path=call("scan",depth,dx,smooth,8,0,"scan_"+prefix)
    a=np.genfromtxt(path,names=True,delimiter=",")
    times={"initial":0.}
    for name in ("mean_charge","mean_energy"):
        d=a[name]-1
        j=np.flatnonzero((d[:-1]<0)&(d[1:]>=0))[0]
        times[name]=float(a['t'][j]-d[j]*.025/(d[j+1]-d[j]))
    return [(spec,prefix,e,t,EPS,0,24) for e,t in times.items()]

if __name__=="__main__":
    with ThreadPoolExecutor(3) as pool:
        tasks=sum(pool.map(get_tasks,[.02,.01,.005]),[])
        with (OUT/"other_densities.csv").open("w",newline="") as f:
            w=None
            for row in pool.map(measure,tasks):
                if w is None:w=csv.DictWriter(f,fieldnames=row);w.writeheader()
                w.writerow(row);f.flush()
