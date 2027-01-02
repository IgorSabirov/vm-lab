"""Independent passive support and fixed-platform controls, in SI units."""
import csv
import numpy as np
from spectrum import root
from engine import run,initial,crossings
total=.12+3*(.13+.019+.0086)
stiff=total*9.81/.35
state=initial([0.,0.,0.]);final=run(state,.07,90,.0000625,mask=7,stride=20000)[2]
times,Y,_=run(final,.07,10,.0000625,mask=7,stride=2)
fixed_freq=1/np.median(np.diff(crossings(times,Y[:,3])))
rows=[]
for rad in (70,85):
    inertia=.0041+3*.000029+3*(.13+.019+.0086)*(rad/1000)**2
    rows.append(dict(radius_mm=rad,translation_Hz=np.sqrt(stiff/total)/(2*np.pi),
        yaw_Hz=np.sqrt(.41*stiff/inertia)/(2*np.pi),fixed_support_clock_Hz=fixed_freq))
with (root/'data'/'bare.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
