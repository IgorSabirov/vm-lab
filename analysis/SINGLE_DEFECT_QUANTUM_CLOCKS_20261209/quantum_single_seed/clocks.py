"""Two detuned quantum clocks exchanging excitations with a common quantum mode."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import brentq, minimize_scalar

X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.])
pauli=(X,Y,Z)
lower=(X+1j*Y)/2
n=lower.conj().T@lower
I=np.eye(2)
plus=np.array([1.,1.])/np.sqrt(2.)

def kron(*args):
    out=np.array([1.])
    for arg in args:out=np.kron(out,arg)
    return out

class Clocks:
    def __init__(self,levels=3,coupling=1.,detuning=.2):
        self.levels=levels
        ib=np.eye(levels)
        b=np.diag(np.sqrt(np.arange(1,levels)),1)
        self.nA=kron(n,I,ib)
        self.nB=kron(I,n,ib)
        self.bus=kron(I,I,b.conj().T@b)
        self.lowerB=kron(I,lower,ib)
        self.lowerA=kron(lower,I,ib)
        term=kron(lower.conj().T,I,b)+kron(I,lower.conj().T,b)
        self.H=detuning*(self.nA-self.nB)+coupling*(term+term.conj().T)
        self.energy,self.U=eigh(self.H)
        self.psi0=kron(plus,plus,ib[:,0])
        assert np.allclose(self.H@(self.nA+self.nB+self.bus),(self.nA+self.nB+self.bus)@self.H)
    def step(self,psi,time):
        return self.U@(np.exp(-1j*time*self.energy)*(self.U.conj().T@psi))
    def pulse(self,psi,angle):
        return psi*np.exp(-1j*angle*self.nA.diagonal())
    def observe(self,psi,op):
        return np.vdot(psi,op@psi)
    def pair(self,psi):
        v=psi.reshape(4,self.levels)
        return v@v.conj().T
    def bloch(self,psi):
        rho=self.pair(psi)
        return np.array([np.trace(rho@kron(p,I)).real for p in pauli])
    def chsh(self,psi):
        rho=self.pair(psi)
        T=np.array([[np.trace(rho@kron(p,q)).real for q in pauli] for p in pauli])
        U,s,Vh=np.linalg.svd(T)
        weight=s[:2]/np.linalg.norm(s[:2]) if s[0]>0 else np.ones(2)/np.sqrt(2)
        a,ap=U[:,0],U[:,1]
        b,bp=weight[0]*Vh[0]+weight[1]*Vh[1],weight[0]*Vh[0]-weight[1]*Vh[1]
        corr=[a@T@b,a@T@bp,ap@T@b,ap@T@bp]
        value=corr[0]+corr[1]+corr[2]-corr[3]
        assert abs(value-2*np.linalg.norm(s[:2]))<1e-12
        return float(value),dict(a=a.tolist(),ap=ap.tolist(),b=b.tolist(),bp=bp.tolist(),E=corr)
    def follow(self,psi,t):
        out=self.step(psi,t)
        return out, self.observe(out,self.nA).real, self.observe(out,self.lowerB)
    def probe(self,psi,lag,eps=.001):
        base=self.step(psi,lag)
        minus=self.step(self.pulse(psi,-eps),lag)
        plus=self.step(self.pulse(psi,eps),lag)
        zm,z0,zp=[self.observe(x,self.lowerB) for x in (minus,base,plus)]
        response=(np.angle(zp*z0.conjugate())-np.angle(zm*z0.conjugate()))/(2*eps)
        return float(response),float(2*abs(z0)),float(abs(zp-zm)/(2*eps))
def run():
    model=Clocks(); control=model.psi0; delayed=model.pulse(control,np.pi/3)
    times=np.linspace(0,12,1201)
    def difference(t):
        return model.follow(delayed,t)[1]-model.follow(control,t)[1]
    delta=np.array([difference(t) for t in times])
    roots=[brentq(difference,a,b,xtol=1e-13)
           for a,b,v,w in zip(times[1:-1],times[2:],delta[1:-1],delta[2:]) if v*w<0]
    matches=[]
    for t in roots:
        a,na,_=model.follow(control,t);b,nb,_=model.follow(delayed,t)
        assert abs(na-nb)<1e-12
        vals=[]
        for p in (a,b):
            resp,contrast,transverse=model.probe(p,1)
            assert abs(model.probe(p,1,eps=.0005)[0]-resp)<3e-6
            assert abs(model.probe(p,0)[0])<1e-10
            vals.append(dict(phase_response_after_lag_1=resp,contrast_B_at_readout=contrast,
                             transverse_response=transverse,CHSH_at_match=model.chsh(p)[0]))
        matches.append(dict(time=t,nA=na,control=vals[0],delay=vals[1],trace_distance_A=float(np.linalg.norm(model.bloch(a)-model.bloch(b))/2)))
    best=(-np.inf,None);series=[]
    for t in times:
        row=[t]
        for case,psi in [('control',control),('delay',delayed)]:
            p,occ,zB=model.follow(psi,t)
            zA=model.observe(p,model.lowerA)
            S,_=model.chsh(p)
            if case=='delay' and S>best[0]:best=(S,t)
            row.extend([occ,abs(zA)*2,abs(zB)*2,np.angle(zA*zB.conjugate()),S])
        series.append(row)
    result=minimize_scalar(lambda t:-model.chsh(model.step(delayed,t))[0],
                           bounds=(best[1]-.01,best[1]+.01),method="bounded",options=dict(xatol=1e-11))
    t=float(result.x)
    bellstate=model.step(delayed,t)
    S,settings=model.chsh(bellstate)
    cnt,refsettings=model.chsh(model.step(control,t))
    # Check against direct expm and a larger bus, without conditioning on a bus measurement.
    larger=Clocks(levels=5)
    b2=larger.step(larger.pulse(larger.psi0,np.pi/3),t)
    assert np.max(np.abs(larger.pair(b2)-model.pair(bellstate)))<1e-11
    assert np.max(abs(expm(-1j*model.H*t)@delayed-bellstate))<1e-11
    decoupled=Clocks(coupling=0)
    absent=decoupled.step(decoupled.pulse(decoupled.psi0,np.pi/3),t)
    assert abs(decoupled.chsh(absent)[0]-2)<1e-12
    assert abs(decoupled.probe(absent,1)[0])<1e-12
    payload=dict(initial_delay_radians=np.pi/3,frequency_detunings=[.2,-.2],couplings=[1.,1.],first_and_later_population_matches=matches,
                 bell=dict(time=t,scan_interval=[0,12],S_delay=S,settings=settings,S_control_own_settings=cnt,
                           contrast_A=float(2*abs(model.observe(bellstate,model.lowerA))),contrast_B=float(2*abs(model.observe(bellstate,model.lowerB)))),
                 decoupled_control=dict(CHSH=decoupled.chsh(absent)[0],phase_transfer=decoupled.probe(absent,1)[0]))
    Path("clocks.json").write_text(json.dumps(payload,indent=2))
    names=["nA","contrast_A","contrast_B","phase_A_minus_B","CHSH_max"]
    with Path("clocks.csv").open("w") as f:
        w=csv.writer(f);w.writerow(["g_t"]+[name+"_"+case for case in ("control","delay") for name in names]);w.writerows(series)
    print(json.dumps(dict(match=matches[0],bell=payload['bell'],decoupled=payload['decoupled_control']),indent=2))
if __name__=="__main__":run()
