"""Replay archived matched initial data and measure amplitude and phase energies."""
import json
import os
import sys
from pathlib import Path
from time import perf_counter

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from evolve import evolve

BASE = "b0dc3556dea68cf83c5c106dcf76848270a5a240"
MATCHED = "e2bf08b4edc0f6c5d83fc3852c405de32535e7c6"


def split(phi, dphi):
    mag = np.abs(phi)
    nonzero = mag > 0
    unit = np.divide(phi,mag,out=np.zeros_like(phi),where=nonzero)
    projected = unit.conj()*dphi
    return np.stack((projected.real**2,projected.imag**2,np.where(nonzero,0.,abs(dphi)**2)))


def sample(t,r,phi,pi):
    dr=r[1]
    radial = np.diff(phi)/dr
    mid=(phi[1:]+phi[:-1])*.5
    mid_r=(r[1:]+r[:-1])*.5
    time_components=split(phi,pi)
    spatial_components=split(mid,radial)
    rows=[]
    for limit in (4.,16.):
        j=int(round(limit/dr))
        kinetic=np.trapezoid(4*np.pi*r[:j+1]**2*time_components[:,:j+1],dx=dr,axis=1)
        grad=4*np.pi*dr*np.sum(mid_r[:j]**2*spatial_components[:,:j],axis=1)
        ktotal=np.trapezoid(4*np.pi*r[:j+1]**2*np.abs(pi[:j+1])**2,dx=dr)
        gtotal=4*np.pi*dr*np.sum(mid_r[:j]**2*np.abs(radial[:j])**2)
        kerr=abs(sum(kinetic)-ktotal)/max(1.,ktotal)
        gerr=abs(sum(grad)-gtotal)/max(1.,gtotal)
        assert max(kerr,gerr)<1e-12
        rows.append(dict(t=t,requested_radius=limit,radius=r[j],temporal=kinetic.tolist(),
                         spatial=grad.tolist(),temporal_sum_error=kerr,spatial_sum_error=gerr))
    return rows


def main():
    fine=json.loads((ROOT/"results"/BASE/"dynamics.json").read_text())["runs"]
    pairs=json.loads((ROOT/"matched/results"/MATCHED/"matched.json").read_text())["cases"]
    # The zero case explicitly retains the unassigned energy at an undefined phase.
    phi=np.array([0,1j,2-1j],dtype=complex)
    dp=np.array([2j,2,1+2j],dtype=complex)
    unit=np.exp(.74j)
    assert np.allclose(split(phi,dp).sum(axis=0),abs(dp)**2)
    assert split(phi,dp)[2,0]==4 and np.allclose(split(phi*unit,dp*unit),split(phi,dp))
    tic=perf_counter()
    evolve(256,.97,end=2,record=False)
    calibration=perf_counter()-tic
    forecast=calibration*(24/2)*sum(2*(p["expanded"]["n"]/256)**2 for p in pairs)
    timing=dict(calibration_s=calibration,forecast_s=forecast,range_s=[.5*forecast,2*forecast])
    print(timing,flush=True)
    tic=perf_counter()
    cases=[]
    for pair in pairs:
        for label,ref in [("compressed",fine[pair["reference_case"]]),("expanded",pair["expanded"])]:
            rows=[]
            def collect(t,r,phi,pi):
                rows.extend(sample(t,r,phi,pi))
            run,_=evolve(ref["n"],ref["scale"],width=ref["width"],sample=collect)
            comparisons=[]
            for a,b in zip(run["history"],ref["history"],strict=True):
                assert a["t"]==b["t"] and len(a["crossings"])==len(b["crossings"])
                comparisons.extend(abs(a[k]-b[k]) for k in ("core","central_charge","E_exc","Q_exc"))
                comparisons.extend(abs(x-y) for x,y in zip(a["crossings"],b["crossings"]))
            assert max(comparisons)<1e-7
            cases.append(dict(branch=label,n=ref["n"],width=ref["width"],scale=ref["scale"],
                              max_archive_difference=max(comparisons),rows=rows))
    timing["actual_s"]=perf_counter()-tic
    timing["actual_over_forecast"]=timing["actual_s"]/forecast
    data=dict(source=os.getenv("GITHUB_SHA"),reference_dynamics=BASE,reference_pairs=MATCHED,
              component_order=["amplitude","phase","unassigned_at_zero"],
              normalization="absolute energies, normal Minkowski frame, 4*pi*r^2 dr",
              timing=timing,cases=cases)
    out=ROOT/"output"
    out.mkdir(exist_ok=True)
    (out/"phase_split.json").write_text(json.dumps(data,indent=1,allow_nan=False)+"\n")
    print("Measured",len(cases),"histories")

if __name__=="__main__":
    main()
