"""M1: independent symmetry reduction, all initial signs on six oscillators."""
from math import sin,cos,tanh,fsum
import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
import csv
path=Path(__file__).resolve().parent
v=7.911928892887589
g=9.81
r=.0086*.027-.019*.025
I=.0086*.027**2+.019*.025**2
M=.12+7*(.13+.019+.0086)
def orbit(m,center=v,T=38,step=.009,tol=2e-10):
    # t, positive satellites, negative satellites. Classes of size zero are spectators.
    weights=(1,m,6-m)
    def rate(t,y):
        x,c,a,b,u,w,h,j=y
        forces=[-M*(g/.35*x+.047*u)]
        mass=[M]
        pend=[]
        for n,q,z in zip(weights,(c,a,b),(w,h,j)):
            zeta=tanh(z/.05)
            G=(tanh((q*zeta+.192)/.05)-tanh((q*zeta-.273)/.05))/2
            F=r*g*sin(q)-2.4e-6*z+4.51e-5*zeta*G
            B=r*cos(q)
            forces.append(n*(r*sin(q)*z*z-B*F/I))
            mass.append(-n*B*B/I)
            pend.append((F,B))
        acc=fsum(forces)/fsum(mass)
        return [u,w,h,j,acc]+[(F-B*acc)/I for F,B in pend]
    def up(t,y):return y[1]
    up.direction=1
    y0=[0]*5+[center,v,-v]
    sol=solve_ivp(rate,[0,T],y0,rtol=tol,atol=tol*.01,max_step=step,method='DOP853',
        events=up if center==v else None,t_eval=np.arange(4001)/4000 if T==1 else None)
    assert sol.success
    if T==1:return rate(0,y0)[5], np.max(abs(sol.y[1])), np.max(abs(sol.y[2]))
    t=sol.t_events[0];t=t[t>1e-8][:64]
    assert len(t)==64 and min(np.diff(t))>0
    return t
def save(f,mat):
    np.savetxt(path/f,np.c_[np.arange(1,65),mat],delimiter=',',header='k,'+','.join('m'+str(i) for i in range(7)),comments='',fmt=['%d']+['%.14g']*7)
if __name__=='__main__':
    A=np.array([orbit(m) for m in range(7)]).T
    save('ticks.csv',A)
    B=np.array([orbit(m,step=.0045,tol=1.e-12) for m in range(7)]).T
    save('refined.csv',B)
    print('DOP853 max error',np.max(abs(B-A)))
    with open(path/'quiet.csv','w') as f:
        out=csv.writer(f);out.writerow(['m','center_speed','center_acc','max_abs_center','max_abs_pos'])
        for m in range(7):
            for c in [0.,1.e-8]:
                out.writerow([m,c,*orbit(m,c,1,.002,1.e-12)])
