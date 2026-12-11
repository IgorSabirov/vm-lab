from ctypes import CDLL,c_double,c_int
from pathlib import Path
import sys
import csv
import numpy as np
from scipy.integrate import cumulative_simpson,simpson
from scipy.optimize import minimize_scalar,brentq
from scipy.linalg import eig

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'engine'))
from engine import p,ptr,lib
from floquet import prepare,scale
flow=CDLL(str(ROOT/'flow.so'))
flow.fundamental.argtypes=[ptr,c_double,c_double,c_int,c_int,ptr,ptr,ptr]
def derivatives(q,r):
    m=np.empty((6,6));force=np.empty(6)
    lib.matrices(p(q),r,p(m),p(force))
    return np.r_[q[6:],np.linalg.solve(m,force)]
def period_map(q,r,T,n,stride):
    hist=np.empty((n+1,12))
    phi=np.empty((n+1,12,12))
    force=np.zeros((n+1,12,3))
    accel=np.empty((n+1,6,3))
    flow.fundamental(p(q),r,T,n,stride,p(hist),p(phi),p(accel))
    force[:,6:]=accel
    return hist,phi,force

def orbit(r,guess):
    q,T=guess[0].copy(),guess[1]
    for i in range(12):
        h,phi,_=period_map(q,r,T,96,24)
        residual=np.r_[(h[-1]-q)/scale,q[9]/scale[9]]
        if np.max(abs(residual))<2e-12:
            return q,T
        matrix=np.zeros((13,13))
        matrix[:12,:12]=phi[-1]-np.eye(12)
        matrix[:12,-1]=derivatives(h[-1].copy(),r)/scale
        matrix[-1,9]=1.
        upd=np.linalg.solve(matrix,-residual)
        q+=scale*upd[:12];T+=upd[-1]
    raise RuntimeError('Orbit did not close')

class Model:
    def __init__(self,r_mm,q,T,n):
        self.r_mm=r_mm;self.q=q;self.T=T;self.n=n
        self.h,self.phi,b=period_map(q,r_mm/1000,T,n,max(1,int(np.ceil(3072/n))))
        self.M=self.phi[-1]
        self.mu,self.v=eig(self.M)
        self.iv=np.linalg.inv(self.v)
        self.t=np.linspace(0,T,n+1)
        self.b=np.linalg.solve(self.phi,b)
        self.closure=np.max(abs((self.h[-1]-q)/scale))
        angles=simpson(self.h[:,3:6]*np.exp(-2j*np.pi*self.t[:,None]/T),x=self.t,axis=0)
        self.gap=np.angle(angles[1:]/angles[:-1],deg=True)
        self.neutral=np.argmin(abs(self.mu-1))
    def driven(self,f,ch=0):
        phase=np.exp(2j*np.pi*f*self.t)
        b=self.b[:,:,ch] if isinstance(ch,int) else self.b@ch
        integrand=b*phase[:,None]
        increments=cumulative_simpson(integrand.real,x=self.t,axis=0,initial=0)+1j*cumulative_simpson(integrand.imag,x=self.t,axis=0,initial=0)
        injected=self.M@increments[-1]
        initial=np.linalg.solve(phase[-1]*np.eye(12)-self.M,injected)
        trace=np.einsum('nij,nj->ni',self.phi,initial+increments)
        H=simpson(trace*phase.conj()[:,None],x=self.t,axis=0)/self.T*scale
        return H,initial,injected
    def dip(self):
        result=minimize_scalar(lambda f:abs(self.driven(f)[0][4])*1e9,
              bounds=(5/self.T-.050,5/self.T-.020),method='bounded',options={'xatol':1e-12})
        f=result.x
        h=self.driven(f)[0]*1e9
        derivative=(self.driven(f+1e-6)[0][4]-self.driven(f-1e-6)[0][4])*1e9/(2e-6)
        signed=(h[4]*np.conj(derivative)/abs(derivative)).imag
        return f,h,signed
def write(name,rows):
    with (ROOT/name).open('w',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
