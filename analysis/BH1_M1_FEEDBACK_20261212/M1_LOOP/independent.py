"""Mechanics from tick six, shared prehistory and incident field. No C++ event times used beyond six."""
import sys,math,csv
from pathlib import Path
from scipy.integrate import solve_ivp
import numpy as np
import pandas as pd
p=Path(sys.argv[1]);r=Path(sys.argv[2])
comp=pd.read_csv(r/'measurements.csv',float_precision='round_trip')
rows=[]
for N in [4096,8192]:
 h0=np.loadtxt(p/f'{N}A.events')[-1,2]
 for f in ['A','C']:
    t6=np.loadtxt(p/f'{N}{f}.events')[-1,1]
    file=p/f'{N}{f}.incident'
    with file.open() as src:
        h,j=map(float,src.readline().split());drv=np.loadtxt(src)
    for memory in ['A','C']:
        v=np.loadtxt(p/f'{N}{memory}.events')[:,2]
        # Algebraically equivalent threshold applied directly to energies.
        bit=int(h0*h0<(.94250965-2.2521081932179547*.97797416587227193)*v[0]**2+2.2521081932179547*v[2]**2)
        for name in ['off','on','root']:
            sel=comp[(comp.N==N)&(comp.test==name)&(comp.field==f)&(comp.memory==memory)].iloc[0]
            a=0 if name=='off' else sel.a_mrad*1.e-3
            sign=1-2*bit
            def rhs(t,y):
                q,w=y
                z=(t6+t)/h-j
                k=int(z)
                u=(drv[k]+(z-k)*(drv[k+1]-drv[k]))/1.3
                shift=sign*a*(-math.expm1(-t/.005))
                s=math.tanh(w/.05)
                pos=s*q-shift
                m=45.1e-6*s*(1/(1+math.exp(-40*(pos+.192)))-1/(1+math.exp(-40*(pos-.273))))
                return (w,(m-3.e-6*w-.0012*u*math.cos(q)-9.81*.0002428*math.sin(q))/(.0086*.027**2+.019*.025**2))
            def event(t,y):return y[0]
            event.direction=1
            sol=solve_ivp(rhs,(0,.58),(0,h0),method='DOP853',rtol=3.e-13,atol=1.e-14,max_step=h*1.55,events=event)
            assert sol.success and sol.t_events[0].size==2
            P=sol.t_events[0][-1]
            rows.append([N,name,f,memory,bit,P,sol.y_events[0][-1,1],(P-sel.period)*1e9,sol.nfev])
df=pd.DataFrame(rows,columns='N test field memory bit P v7 error_ns evals'.split())
df.to_csv(r/'independent.csv',index=False)
print(df.groupby(['N','test']).error_ns.agg(['min','max']))
assert df.error_ns.abs().max()<1
