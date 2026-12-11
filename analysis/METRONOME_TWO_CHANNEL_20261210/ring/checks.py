"""Independent mechanical identities, convergence, and a radius scan."""
from engine import lib,p,initial,assess,run
from experiment import OUT,write,mapped,capture
import numpy as np
import json

def point_mass_matrix(q,r):
    ans=np.zeros((6,6),dtype=q.dtype)
    ans[:2,:2]=.12*np.eye(2)
    ans[2,2]=.0041+3*.000029
    for i,alpha in enumerate(np.arange(3)*2*np.pi/3):
        ix=3+i
        er=np.array([np.cos(q[2]+alpha),np.sin(q[2]+alpha)])
        et=np.array([-er[1],er[0]])
        for mass,lever in ((.13,0.),(.019,-.025),(.0086,.027)):
            offset=r*er+lever*np.sin(q[ix])*et
            jac=np.zeros((3,6),dtype=q.dtype)
            jac[:2,:2]=np.eye(2)
            jac[:2,2]=[-offset[1],offset[0]]
            jac[:2,ix]=lever*np.cos(q[ix])*et
            jac[2,ix]=-lever*np.sin(q[ix])
            ans+=mass*jac.T@jac
    return ans
def main():
    errs=[]
    for seed in range(12):
        rng=np.random.default_rng(seed)
        r=rng.uniform(.04,.5)
        q=rng.uniform(-.8,.8,6);v=rng.normal(size=6); y=np.r_[q,v]
        m=np.empty((6,6));f=np.empty(6)
        lib.matrices(p(y),r,p(m),p(f))
        dM=np.array([point_mass_matrix(q+1j*1e-20*z,r).imag/1e-20 for z in np.eye(6)])
        # C_i = (dM/dt v)_i - 1/2 v^T (partial_i M) v.
        inertial=np.einsum('k,kij,j->i',v,dM,v)-.5*np.einsum('j,ijk,k->i',v,dM,v)
        total=.12+3*(.13+.019+.0086)
        spring=total*9.81/.35*np.array([1,1,.41]); visc=total*.047*np.array([1,1,.41])
        S=np.tanh(v[3:]/.05); z=S*q[3:]
        escap=.5*.0000451*S*(np.tanh((z+.192)/.05)-np.tanh((z-.273)/.05))
        force=np.r_[-spring*q[:3]-visc*v[:3],(.0086*.027-.019*.025)*9.81*np.sin(q[3:])-.0000024*v[3:]+escap]-inertial
        # Generalized momentum test for the instantaneous constraint.
        from engine import latch
        errors=[]
        for mask in (3,4,7,8):
            yy=latch(y,r,mask)
            free=[j for j in range(6) if not mask&(1<<j)]
            errors.append(max(abs((m@(yy[6:]-v))[free])))
        errs.append([np.max(abs(m-point_mass_matrix(q,r))),np.max(abs(f-force)),max(errors)])
    maximum=np.max(errs,axis=0)
    assert np.max(maximum)<1e-12
    (OUT/'checks.json').write_text(json.dumps(dict(zip(('max_mass_matrix','max_force_vector','max_latch_momentum'),maximum)),indent=2))
    rows=mapped(capture,[(r,i,.002,1250) for r in [.28,.31,.33,.34,.35,.37,.40] for i in [0,2,12]])
    write('radius_scan',rows)
if __name__=='__main__':main()
