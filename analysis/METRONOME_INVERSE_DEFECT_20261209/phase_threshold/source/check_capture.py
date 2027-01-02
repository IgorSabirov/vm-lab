"""Independent fixed-step RK4 check, including the mirror detuning."""
import json
from pathlib import Path
import numpy as np
from phase_test import DETUNING, M, N, OUT, rotation

peaks = np.array([1.4,1.6999,1.701,1.8])[:,None]
period, cycle = rotation(DETUNING)[1:]
angles, speeds = cycle.sol(np.arange(32)*period/32)


def check(dt, sign):
    a = sign*np.broadcast_to(angles,(len(peaks),len(angles))).copy()
    v = sign*np.broadcast_to(speeds,a.shape).copy()
    def gain(t):
        return 1+(peaks-1)*max(0,min(t/200,1,(560-t)/200))
    def accel(a,v,k):
        return (sign*DETUNING-v-k*np.sin(a))/M
    for i in range(round(960/dt)):
        t=i*dt
        k0,km,k1=gain(t),gain(t+dt/2),gain(t+dt)
        v1=v
        a1=accel(a,v,k0)
        v2=v+.5*dt*a1
        a2=accel(a+.5*dt*v1,v2,km)
        v3=v+.5*dt*a2
        a3=accel(a+.5*dt*v2,v3,km)
        v4=v+dt*a3
        a4=accel(a+dt*v3,v4,k1)
        a=a+dt*(v1+2*v2+2*v3+v4)/6
        v=v+dt*(a1+2*a2+2*a3+a4)/6
        if i+1==round(860/dt):
            prior=a.copy()
    mask=(np.abs(a-prior)<1e-5)&(np.abs(v)<1e-5)
    return {str(k):int(np.count_nonzero(m)) for k,m in zip(peaks[:,0],mask)}


if __name__=="__main__":
    data={f"dt={dt}, sign={sign}":check(dt,sign) for dt,sign in ((.05,1),(.025,1),(.025,-1))}
    (OUT/"capture_crosscheck.json").write_text(json.dumps(data,indent=2)+"\n")
    print(data)
