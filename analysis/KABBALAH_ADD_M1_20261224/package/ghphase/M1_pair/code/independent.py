"""Second integrator. Reproduce the actual launches, use independent section states."""
import sys,numpy as np
from pathlib import Path
from scipy.integrate import solve_ivp
from concurrent.futures import ProcessPoolExecutor
M=.12+7*(.13+.019+.0086);b=.027*.0086-.025*.019;I=.0086*.027**2+.019*.025**2
m0=np.diag([M]+[I]*7)
L=b*9.81*np.square([1,1.006,1.006,1.006,.994,.994,.994])
MAXH=.006 if '62.5' in sys.argv else .00075
def rhs(t,a):
    mat=m0.copy();u=a[1:8];w=a[9:];v=a[8];sc=np.sin(u)
    mat[0,1:]=mat[1:,0]=b*np.cos(u)
    q=np.tanh(20*w);z=q*u
    f=np.empty(8)
    f[1:]=L*sc-2.4e-6*w+2.255e-5*q*(np.tanh(20*(z+.192))-np.tanh(20*(z-.273)))
    f[0]=b*sc.dot(w*w)-M*(9.81/.35*a[0]+.047*v)
    return np.concatenate((a[8:],np.linalg.solve(mat,f)))
def one(i,n,initial):
    def event(t,a):return a[i+1]
    event.direction=1.
    if i==0:event.terminal=n+1 # launch and section both have theta_t=0
    return event
def flight(y,n,initial):
    sol=solve_ivp(rhs,(0,n+1),y,method='DOP853',events=[one(j,n,initial) for j in range(7)],rtol=4e-13,atol=2e-15,max_step=MAXH)
    assert sol.status==1
    ts=[v[v>1e-8] for v in sol.t_events]
    assert len(ts[0])==n, (n,sol.t_events[0])
    ev=np.full((7,n+4),np.nan)
    for j,row in enumerate(ts):ev[j,:len(row)]=row
    return sol.y_events[0][-1],ev
def go(pair):
    u,x=pair
    raw,pre=flight(u,3,True);y=raw.copy(); y[0]=x;y[8]=.01;y[1]=0.
    orig=flight(y,6,False)[1];y[0]=-x
    swap=flight(y,6,False)[1];return raw,pre,np.array([orig,swap])
if __name__=='__main__':
    dest=Path(sys.argv[1]);src=np.load(dest/('run_'+sys.argv[2]+'.npz'))
    with ProcessPoolExecutor(6) as pool:
        raw,pre,times=map(np.array,zip(*pool.map(go,zip(src['init'],src['y'][:,0]))))
    np.savez_compressed(dest/('adaptive_'+sys.argv[2]+'.npz'),raw=raw,pre=pre,times=times)
    print('max adaptive board residuals',np.max(abs(raw[:,[0,8]]-src['y'][:,[0,8]]),axis=0))
