"""Hypothetical controlled composition. Backward map never receives a saved trajectory."""
import sys,csv,itertools
from pathlib import Path
import numpy as np
import dense
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'md'))
from sim import MD,init,wrap,share,L,origin,other
dense.law='G'
assert __debug__ and (origin,other)==(168,171)
def canon(z):
 k=next(j for j,(_,a,b) in enumerate(z) if b==0)
 return z[k:]+z[:k]
def text(z):
 return ''.join('%X'%m for m,_,_ in canon(z))
def linked(z,x,v,s,write,read):
 j=next(j for j,(_,a,b)in enumerate(z)if a==0)
 m,a,b=z[j];u=m&5;w=(m&10)>>1
 active=b!=None and u!=w
 dx=wrap(x[origin]-x[other]);r=np.linalg.norm(dx);e=dx/r
 d=float((v[origin]-v[other])@e)
 p=(v[origin]+v[other]).copy();k=np.sum(v[[origin,other]]**2)/2
 dtest=-d if active and write and s>0 else d
 reflect=bool(active and write);swap=bool(active and read and dtest<0)
 for op in ('WR' if s>0 else 'RW'):
  if op=='W' and reflect:
   v[origin]-=d*e;v[other]+=d*e
  if op=='R' and swap:
   z=z[:];z[j]=(w+2*u,a,b)
 dp=np.max(abs(v[origin]+v[other]-p));dk=abs(k-np.sum(v[[origin,other]]**2)/2)
 assert dp<1e-11 and dk<1e-11
 return z,v,[int(active),b if b!=None else '',int(reflect),int(swap),dtest,r,L/2-max(abs(dx)),dp,dk]
def free(md,x,v,s):
 md.reset(x%L,v*s);md.run(.125)
 return md.field('x')%L,md.field('v')*s,md.l.get_thermo('etotal')
def tick(md,z,x,v,s,write,read):
 if s<0:z,v,r=linked(z,x,v,s,write,read)
 pre,z=dense.step(z,s)
 splits=sum(m in [3,12]for m,_,_ in pre)
 merges=len(pre)-len(z)+splits
 assert merges>=0
 x,v,E=free(md,x,v,s)
 if s>0:z,v,r=linked(z,x,v,s,write,read)
 return z,x,v,[text(z),len(z),splits,merges,*r,share(v),E,np.linalg.norm(v.sum(axis=0))]
modes={'free':(0,0),'write':(1,0),'read':(0,1),'both':(1,1)}
def run(seed,sign,dest,rate):
 md=MD(1/rate);x0,v0=init(seed,1,1);md.reset(x0,v0)
 E0=md.l.get_thermo('etotal')
 dest.mkdir(exist_ok=True,parents=True)
 with (dest/f'{seed}_{sign}.csv').open('w') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow('seed sign start mode path k t word length splits merges active B write swap radial_test radius cut_gap impulse_error kinetic_error share energy momentum relative_energy_error echo_tags echo_dx echo_dv'.split())
  for start,mode in itertools.product(['7BC','46980'],modes):
   x,v=x0.copy(),v0.copy();z=dense.parse(start);traj=[(canon(z),x.copy(),v.copy())]
   for leg,s in [('out',sign),('back',-sign)]:
    for k in range(1,17):
     z,x,v,r=tick(md,z,x,v,s,*modes[mode]);tau=k if leg=='out' else 16-k
     if leg=='out':
      traj.append((canon(z),x.copy(),v.copy()));echo=['']*3
     else:
      zm,xm,vm=traj[tau];echo=[int(canon(z)==zm),np.max(abs(wrap(x-xm))),np.max(abs(v-vm))]
     w.writerow([seed,sign,start,mode,leg,k,sign*tau,*r,abs((r[-2]-E0)/E0),*echo])
    f.flush()
   print(seed,sign,start,mode,*echo,flush=True)
 md.close()
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]),int(sys.argv[4]))
