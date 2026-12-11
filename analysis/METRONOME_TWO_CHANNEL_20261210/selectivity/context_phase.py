"""Identical waveform, varied phase of the autonomous orbit before the packet."""
from copy import copy
import csv
import numpy as np
from spectrum import get, root
from experiment_gate import phase_row

def phase_gate(mod,beat,side,fraction):
    m=copy(mod);j=round(fraction*m.n)
    coeff=np.roll(m.coeff,-j,axis=0);m.hist=np.roll(m.hist[:-1],-j,axis=0)
    flow=np.eye(12);drive=np.zeros(12,complex)
    e=np.exp(2j*np.pi*(5+side/beat)/m.n)
    for k,c in enumerate(coeff):
        A=c[:12,:12]
        drive=A@drive+(c[:12,14]+c[:12,15]*e)*e**k; flow=A@flow
    m.D=flow
    left,error=phase_row(m)
    periods=round(20.5*beat);per=e**m.n
    response=(left@drive)*(1-per**periods)/(1-per)
    return dict(radius_mm=round(1000*m.r),panels=m.n,side=side,start_fraction=fraction,
                f_Hz=(5+side/beat)/m.P,cycles=periods,cos_advance_us_per_uNm=response.real*1e6,
                sin_advance_us_per_uNm=response.imag*1e6)
if __name__=='__main__':
    rows=[]
    for rad,beat in [(70,52),(85,54)]:
        for n,steps,eps in ((384,38400,.0004),(768,38400,.001)):
            m=get(rad,n,steps,eps)
            for s in (-1,1):
                for i in range(32):rows.append(phase_gate(m,beat,s,i/32))
    with (root/'data'/'context.csv').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    for row in rows:
        if row['panels']==768 and row['start_fraction'] in (0,.25,.5,.75):
            print(row['radius_mm'],row['side'],row['start_fraction'],round(row['cos_advance_us_per_uNm'],3))
