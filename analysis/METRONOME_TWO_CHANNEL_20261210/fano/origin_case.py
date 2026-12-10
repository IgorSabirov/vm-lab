"""Scan the same carrier feature around harmonic five after adjusting one spring."""
import json,sys
import numpy as np
from scipy.optimize import minimize_scalar
from spectrum import get
rows=[]
for rad in (70,85):
    a=get(rad)
    center=5/a.P
    opt=minimize_scalar(lambda x: abs(a([x])[0,0]),bounds=(center-.05,center-.022),
                        method='bounded',options={'xatol':1e-8})
    total,t,r=a([opt.x])[0,:3]
    rows.append(dict(radius_mm=rad,clock_Hz=1/a.P,minimum_Hz=opt.x,detuning_Hz=opt.x-center,
                     cancellation_dB=20*np.log10(abs(total)/np.hypot(abs(t),abs(r))),
                     ratio=abs(t/r),phase_deg=np.angle(t/r,deg=True)))
print(json.dumps(rows))
