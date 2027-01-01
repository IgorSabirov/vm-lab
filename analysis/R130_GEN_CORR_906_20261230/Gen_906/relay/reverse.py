from pathlib import Path
import csv, sys
import numpy as np
from scipy.linalg import expm
out=Path(sys.argv[1])
w=np.sqrt(2.04)
err=[]
for r in csv.DictReader(open(out/'timeline.csv')):
    if r['noise']=='common' or float(r['D'])==0:
        phase=w*float(r['t_abs'])*int(r['sign'])
        p=.1*(1-np.cos(phase))*np.sin(phase)/w**3
        err.append(abs(float(r['contrast'])-p))
assert max(err)<1e-10
sys.path.insert(0,str(Path('input/quantum').absolute()))
from clocks import Clocks
c=Clocks()
rng=np.random.Generator(np.random.PCG64(906135))
N=np.array([q.diagonal().real for q in (c.nA,c.nB,c.bus)])
with (out/'reversal.csv').open('w') as f:
    o=csv.writer(f)
    o.writerow(['steps','noise','D','rep','sign','return_error','pB'])
    for n in [16,32,64]:
        dt=1.25/n
        U=expm(-.5j*dt*c.H)
        for mode in ['common','local']:
            for d in [1/32,1/8,1/2,2]:
                for rep in range(16):
                    eta=rng.normal(size=(n,1 if mode=='common' else 3))*np.sqrt(2*d*dt)
                    diag=np.exp(-1j*(np.broadcast_to(eta,(n,3))@N))
                    forward=[U@(v[:,None]*U) for v in diag]
                    backward=[k.conj().T for k in forward[::-1]]
                    seed=c.pulse(c.psi0,np.pi/6)
                    for s,first,second in [(1,forward,backward),(-1,backward,forward)]:
                        y=seed
                        for m in first:y=m@y
                        p=c.observe(y,c.nB).real
                        for m in second:y=m@y
                        a=np.max(abs(y-seed))
                        assert a<1e-10
                        o.writerow([n,mode,d,rep,s,a,p])
print('closed analytic contrast max error',max(err),'rows',len(err))
