"""Thermal-only calculation. Release in a photon-temperature slice at fixed injected fraction.
Variables x=ln(T0/T), g=ln(aT/(a_start*T0)), z=ln(Tnu/T). No nuclear networks here.
"""
import sys,csv,math,json
import numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from math import exp,log,expm1,sqrt,pi
file=Path(sys.argv[1])
out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
p=np.load(file); T0,T1,norm=map(float,[p['T0'],p['T1'],p['norm']])
tab=CubicSpline(p['x'],p['coeff'])
nu=7/8*(4/11)**(4/3);gamma=pi*pi/15
xe=log(T0/T1)
def go(x0,ini,R,end,step=.035):
    gstar=ini[0]
    def rhs(x,s):
        g,z=s
        T=T0*exp(-x)
        e,w,d,c1,c2=tab(x)
        n=7*pi*pi/40*exp(4*z)
        H=norm*T*T*sqrt(e+n+gamma*R*exp(4*(gstar-g)))
        q=T**5*(-c1*expm1(9*z)-c2*exp(4*z)*expm1(z))/H
        r=d/(3*w+q)
        return r-1,1-r+r*q/(4*n)
    sol=solve_ivp(rhs,(x0,end),ini,method='DOP853',dense_output=True,max_step=step,rtol=3e-10,atol=1e-12)
    assert sol.success
    return sol
pre=go(0,(0.,0.),0.,xe,.012)
baseline=3*.875*exp(4*pre.y[1,-1])/nu
def calc(Tkev,R,step=.035):
    x0=log(1000*T0/Tkev)
    state=pre.sol(x0)
    g,z=go(x0,state,R,xe,step).y[:,-1]
    return (3*.875*exp(4*z)+R*exp(4*(state[0]-g)))/nu-baseline
A=19/144;B=5/36
temps=[100,125,140,150,154.2,158,163.3,170,185,200,225,250]
with (out/'temperature.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['T_keV','N0','delta_Neff_A','delta_Neff_B','A_half','B_half','R_crit','F_A_crit','F_B_crit'])
    for t in temps:
        crit=brentq(lambda r:calc(t,r)-.30,.01,.45,xtol=1e-9)
        row=[t,baseline,*[calc(t,r) for r in (A,B,A/2,B/2)],crit,crit/A,crit/B]
        w.writerow(row);f.flush();print(row,flush=True)
data={}
for step in [.07,.035,.0175]:
    data[str(step)]={lab:{'T_crit_keV':brentq(lambda T:calc(T,r,step)-.30,120,210,xtol=.00005),
                          'dN158':calc(158,r,step)} for lab,r in [('A',A),('B',B)]}
(out/'crossings.json').write_text(json.dumps(data,indent=2)+'\n')
print(data,flush=True)
