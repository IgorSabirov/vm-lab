"""Separate widths by centered perturbations of the original nonlinear mechanical system."""
from pathlib import Path
import sys,json,csv
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'src/mechanics'))
from model import Model,orbit,scale
from engine import lib,p
source=root/'src/mechanics'
seed=json.loads((source/'orbit.json').read_text())
R=json.loads((source/'summary.json').read_text())['roots'][-1]['R_mm']
rows=[];fits=[]
for dr in [-.8,0.,.8]:
    r=(R+dr)/1000
    q,T=orbit(r,(np.array(seed['state_at_A_turn']),seed['period_s']))
    m=Model(1000*r,q,T,3072)
    offsets=np.angle(m.mu)/(2*np.pi*T)
    ids=sorted(np.flatnonzero((offsets<-.016)&(offsets>-.04)),key=lambda j:offsets[j])
    for mode,j in enumerate(ids,1):
        for steps,amplitude in [(1536,1.e-5),(12288,1.e-5),(24576,1.e-5),(24576,2.e-5)]:
            perturb=amplitude*scale*m.v[:,j].real
            plus=np.ascontiguousarray(q+perturb);minus=np.ascontiguousarray(q-perturb)
            data=[]
            for n in range(61):
                observable=abs(m.iv[j]@((plus-minus)/(2*scale)))
                data.append(observable)
                rows.append(dict(dR_mm=dr,mode=mode,amplitude=amplitude,steps=steps,n=n,t_s=T*n,modal_amplitude=observable))
                if n<60:
                    for y in (plus,minus):lib.advance(p(y),r,0,T/steps,steps,steps,None)
            t=T*np.arange(61);width=-np.polyfit(t,np.log(data),1)[0]/(2*np.pi)
            theory=-np.log(abs(m.mu[j]))/(2*np.pi*T)
            fits.append(dict(dR_mm=dr,mode=mode,amplitude=amplitude,steps=steps,measured_HWHM_Hz=width,floquet_HWHM_Hz=theory,relative_error=abs(width/theory-1)))
for name,data in [('ringdown.csv',rows),('ringdown_fits.csv',fits)]:
    with (root/'results'/name).open('w',newline='') as f:
        w=csv.DictWriter(f,data[0]);w.writeheader();w.writerows(data)
