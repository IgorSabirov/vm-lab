from m1 import *
from scipy.optimize import brentq
def fun(dk):
    loads['tuned']=(.1,dk)
    def res(q):
        y=expand(q);t,z=run(y,'tuned',80e-6)
        return (z-y)[idx]/mag
    sol=root(res,y0[idx]/mag,tol=1e-10)
    assert max(abs(res(sol.x)))<1e-9
    return run(expand(sol.x),'tuned',80e-6)[0]-T
fix=brentq(fun,.1*w*w,.1*w*w+1.,xtol=2e-10)
loads['tuned']=(.1,fix)
tab=[]
for step in (160,80,40):
    dt=step*1e-6
    for tag in ('A','tuned'):
        x,period,err,u,R=orbit(tag,dt)
        amp=2*np.abs(np.fft.rfft(u[:,0])/len(u))
        for kick in (0.,.35,-.35):
            y=x.copy()
            y[13]+=kick;y[14]-=kick
            elapsed=0
            for n in range(1,7):
                p,y=run(y,tag,dt)
                elapsed+=p
                tab.append(dict(load=tag,dm=loads[tag][0],dk=loads[tag][1],step_us=step,T=period,residual=err,multiplier=R,x3_um=1e6*amp[3],start_v=x[9],kick=kick,tick=n,elapsed=elapsed,dt_ns=1.e9*(elapsed-n*period)))
                if step==40 and n in (1,6) and kick==.35: print(tab[-1],flush=True)
save('equal_period.csv',tab)
