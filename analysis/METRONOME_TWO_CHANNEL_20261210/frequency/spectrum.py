"""Complex elastic (same-frequency) susceptibility about the running 120-degree orbit."""
from pathlib import Path
from ctypes import CDLL, c_double, c_int
import sys
import numpy as np
from scipy.linalg import eigvals
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'engine'))
from engine import p,ptr
from floquet import scale,prepare,shoot

def maps(radius,panels,steps,eps):
    start,P,*_=prepare(radius,.001)
    orbit,info=shoot(np.r_[start/scale,P],radius,steps)
    P=orbit[-1]; y=orbit[:-1]*scale
    coeff=np.empty((panels,14,16)); history=np.empty((panels+1,12))
    lib=CDLL(str(root/'lift.so'));lib.lift.argtypes=[ptr,c_double,c_double,c_int,c_int,c_double,ptr,ptr]
    assert steps%panels==0
    lib.lift(p(y),radius,P,panels,steps//panels,eps,p(coeff),p(history))
    return P,coeff,history

class Response:
    def __init__(self,radius,period,coeff,history):
        self.r=radius;self.P=period;self.hist=history
        self.n=len(coeff);self.coeff=coeff
        self.D=np.eye(14)
        for c in coeff:self.D=c[:,:14]@self.D
        self.mu=eigvals(self.D[:12,:12]); self.shadow=eigvals(self.D[12:,12:])

    def __call__(self,frequencies):
        fs=np.atleast_1d(frequencies); answers=[]
        for section in np.array_split(fs,max(1,int(np.ceil(len(fs)/700)))):
            # First-order hold on the harmonic torque, with exact carrier phase
            # factored out at each step. Single-period periodic boundary condition.
            z=np.exp(2j*np.pi*section*self.P/self.n)[:,None]
            state=np.zeros((len(section),14),complex)
            for c in self.coeff:
                state=(state@c[:,:14].T+c[:,14]+z*c[:,15])/z
            mat=np.eye(14)-(1/z[:,0]**self.n)[:,None,None]*self.D
            state=np.linalg.solve(mat,state[:,:,None])[:,:,0]
            out=np.zeros((len(section),6),complex)
            for c,q in zip(self.coeff,self.hist):
                total=state[:,4]*.7; trans=state[:,12]*.7
                # Project pivot motion onto the fixed laboratory tangent of B at phi=0.
                ptrans=.001*(-np.sqrt(3)/2*state[:,0]-.5*state[:,1])
                prot=self.r*np.cos(q[2])*.005*state[:,2]
                out+=np.column_stack([total,trans,total-trans,ptrans+prot,ptrans,prot])
                state=(state@c[:,:14].T+c[:,14]+z*c[:,15])/z
            answers.append(out/self.n)
        return np.vstack(answers)

def get(rad,panels=192,steps=19200,eps=1e-4):
    path=root/'data'/f'map_{rad}_{panels}_{steps}_{eps}.npz'
    if path.exists():
        with np.load(path) as a: return Response(rad/1000,float(a['P']),a['coeff'],a['history'])
    P,coeff,hist=maps(rad/1000,panels,steps,eps)
    np.savez_compressed(path,P=P,coeff=coeff,history=hist)
    return Response(rad/1000,P,coeff,hist)
