"""Read real tick times after releasing a finite sinusoidal torque."""
import csv
from ctypes import CDLL,c_double,c_int
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from spectrum import root, get, p, ptr
from engine import run,crossings
lib=CDLL(str(root/'packet.so'))
lib.packet.argtypes=[ptr,c_double,c_double,c_int,c_int,c_double,c_double,c_double]

def measure(case):
    rad,side,cycles,steps,amp=case
    beat=52 if rad==70 else 54
    mod=get(rad,768,38400,.001);P=mod.P;dt=P/steps;f=(5+side/beat)/P
    late=[]
    for signed in (amp,-amp):
        state=mod.hist[0].copy()
        lib.packet(p(state),rad/1000,P,cycles,steps,f,signed,0.)
        records=[]
        previous=0
        for at in (150,400,700):
            state=run(state,rad/1000,(at-previous)*P,dt,stride=steps*10)[2]
            t,Y,state=run(state,rad/1000,4*P,dt,stride=8)
            records.append(np.array([crossings(t,Y[:,3+j])[:3] for j in range(3)]))
            previous=at+4
        late.append(records)
    rows=[]
    for wait,positive,negative in zip((150,400,700),*late):
        # earlier ticks correspond to a positive advance of asymptotic phase
        dtus=1e6*(negative-positive)/(2*amp)
        rows.append(dict(radius=rad,side=side,cycles=cycles,RK4_steps_per_cycle=steps,
                         peak_uNm=amp,wait_cycles=wait,time_advance_us_per_uNm=np.mean(dtus),
                         spread_across_all_ticks=np.ptp(dtus)))
    return rows
if __name__=='__main__':
    cases=[(r,s,(52 if r==70 else 54)//2,9600,.05) for r in (70,85) for s in (-1,1)]
    cases.extend((70,s,1066,19200,.05) for s in (-1,1))
    with ThreadPoolExecutor(4) as pool, (root/'data'/'nonlinear.csv').open('w') as f:
        writer=None
        for rows in pool.map(measure,cases):
            if writer is None:writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader()
            writer.writerows(rows);f.flush()
