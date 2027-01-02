"""Run from this directory after compiling dynamics.so and lift.so (see README)."""
from concurrent.futures import ThreadPoolExecutor
import csv
import numpy as np
from scipy.optimize import minimize_scalar
from spectrum import get, root
from engine import run, latch, crossings

def write(name, records):
    with (root/'data'/name).open('w') as file:
        writer=csv.DictWriter(file,fieldnames=records[0]); writer.writeheader();writer.writerows(records)

def check(rad):
    m=get(rad,768,38400,.001); r=rad/1000
    y=m.hist[0].copy(); freq=1/m.P
    def sample(mask):
        initial=latch(y,r,mask) if mask else y.copy()
        settled=run(initial,r,300,.000125,mask,stride=100000)[2]
        time,Y,_=run(settled,r,30,.0000625,mask,stride=8)
        observed=[1/np.mean(np.diff(crossings(time,Y[:,3+j]))) for j in range(3)]
        return dict(radius_mm=rad,mask=mask,translation_allowed=int(not mask&3),yaw_allowed=int(not mask&4),
                    f1_Hz=observed[0],f2_Hz=observed[1],f3_Hz=observed[2])
    with ThreadPoolExecutor(4) as pool: runs=list(pool.map(sample,[0,4,3,7]))
    coords=m.hist[:-1,:6]; F=np.fft.rfft(coords-coords.mean(axis=0),axis=0)
    harmonic=np.argmax(abs(F[1:]),axis=0)+1
    results=dict(radius_mm=rad,f0_Hz=freq,x_harmonic=harmonic[0],y_harmonic=harmonic[1],yaw_harmonic=harmonic[2],theta1_harmonic=harmonic[3])
    for name,column in [('angle_min_Hz',0),('pivot_min_Hz',3)]:
        result=minimize_scalar(lambda f:abs(m([f])[0,column]),bounds=(5*freq-.045,5*freq-.012),
                               method='bounded',options={'xatol':1e-9})
        results[name]=result.x
    results['frequency_interaction_Hz']=runs[0]['f1_Hz']-runs[1]['f1_Hz']-runs[2]['f1_Hz']+runs[3]['f1_Hz']
    return runs,results
if __name__=='__main__':
    runs=[]; summaries=[]
    for rad in (70,85):
        rows,row=check(rad);runs+=rows;summaries.append(row)
    write('autonomous.csv',runs);write('readouts.csv',summaries)
