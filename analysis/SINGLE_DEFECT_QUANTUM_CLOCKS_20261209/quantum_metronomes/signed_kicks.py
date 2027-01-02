"""Symmetric sensitivity scan. Phase-response measurement is at a fixed lag g dt=1."""
import csv,json
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from clocks import Clocks
def main():
    m=Clocks();rows=[];bells=[]
    grid=np.linspace(0,12,1201)
    for degrees in [-60,-30,30,60]:
        d=m.pulse(m.psi0,np.deg2rad(degrees));ref=m.psi0
        def diff(t):
            return m.follow(d,t)[1]-m.follow(ref,t)[1]
        delta=[diff(t) for t in grid]
        roots=[brentq(diff,a,b,xtol=1.e-13) for a,b,v,w in zip(grid[1:-1],grid[2:],delta[1:-1],delta[2:]) if v*w<0]
        for j,t in enumerate([0,*roots]):
            a,na,_=m.follow(ref,t);b,nb,_=m.follow(d,t)
            assert abs(na-nb)<1e-12
            resps=[m.probe(p,1.) for p in (a,b)]
            for p,r in zip((a,b),resps):
                assert abs(m.probe(p,1.,eps=.0005)[0]-r[0])<1e-5
            v=abs(resps[1][0]/resps[0][0])
            rows.append(dict(angle_deg=degrees,match=j,g_t=t,pA=na,chi_B_control=resps[0][0],chi_B_shift=resps[1][0],
                             abs_ratio=v,contrast_B_control=resps[0][1],contrast_B_shift=resps[1][1],
                             trace_distance_A=np.linalg.norm(m.bloch(a)-m.bloch(b))/2,
                             chsh_shift_at_match=m.chsh(b)[0]))
        def Bell(t):return m.chsh(m.step(d,t))[0]
        coarse=[Bell(t) for t in grid];ix=int(np.argmax(coarse))
        assert 0<ix<len(grid)-1
        opt=minimize_scalar(lambda t:-Bell(t),bounds=(grid[ix-1],grid[ix+1]),method="bounded")
        t=float(opt.x);bell,settings=m.chsh(m.step(d,t))
        psiC=m.step(ref,t)
        bells.append(dict(angle_deg=degrees,g_t=t,CHSH_shift=bell,settings=settings,CHSH_control_at_same_time=m.chsh(psiC)[0]))
    with open("signed_returns.csv","w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    with open("signed_bell.json","w") as f:json.dump(bells,f,indent=2)
    for x in rows:
        if x["angle_deg"]==-30 and x["match"]<=2:print(x)
    print([x for x in bells if x["angle_deg"]==-30])
if __name__=="__main__":main()
