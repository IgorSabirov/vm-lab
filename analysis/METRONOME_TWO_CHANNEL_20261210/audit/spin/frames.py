"""Davidova et al. Eqs (1), (7) expressed in one laboratory frame; free line."""
import numpy as np
from scipy.linalg import expm
from compare import save

def run():
    rows=[]; k=M=1.
    for m in [.5,1.,2.]:
        mass=np.diag([m,m,M]);K=k*np.array([[1,0,-1],[0,1,-1],[-1,-1,2]])
        # The Heisenberg equations for (q,p) close exactly for this quadratic H.
        D=np.block([[np.zeros((3,3)),np.linalg.inv(mass)],[-K,np.zeros((3,3))]])
        w_plus=np.sqrt(k/m+2*k/M);w_minus=np.sqrt(k/m);alpha=M/(M+2*m)
        for a in [-1.,-.5,0.,.25,.5,1.]:
            B=(1+a)/2;A=(1-a)/2
            r_rel=(B**2-A**2)/(B**2+A**2)
            r_lab=((alpha*B)**2-A**2)/((alpha*B)**2+A**2)
            start=np.array([1.,a,0.,0.,0.,0.]);err=0
            for t in np.linspace(0,13,45):
                lab=(expm(t*D)@start)[:3]
                rel=lab[:2]-lab[2]
                closed=B*np.cos(w_plus*t)+np.array([1.,-1.])*A*np.cos(w_minus*t)
                center=m*(1+a)/(M+2*m)
                pred=center+alpha*B*np.cos(w_plus*t)+np.array([1.,-1.])*A*np.cos(w_minus*t)
                err=max(err, max(abs(closed-rel)),max(abs(pred-lab[:2])))
            assert err<1e-11
            rows.append(dict(m=m,M=M,k=k,a=a,w_plus=w_plus,w_minus=w_minus,
                             r_relative=r_rel,r_lab=r_lab,trajectory_error=err))
    save('davidova_frames.csv',rows)

if __name__=='__main__':run()
