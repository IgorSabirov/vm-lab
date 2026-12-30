from engine import *
from grains import analyze
from pathlib import Path
import json,sys
path=Path('data/states')
def base(k=0):
 return Rotation.from_rotvec(np.array([1,2,3])*k*.21).as_matrix()
def source(k,kind):
 p=seed(0); n=np.ones(3)/np.sqrt(3)
 if kind=='blank':return np.empty((0,3))
 m=np.ones(len(p),bool)
 if kind!='perfect':
  m=~np.any(np.all(np.rint(p[:,None,:]/.775)==np.array([[0,0,0],[2,1,1],[-1,-1,2]])[None,:,:],axis=-1),axis=1)
 if kind=='twin':
  h=p@n;p=p-2*np.minimum(h,0)[:,None]*n
  # To twin the negative half, reflect the positive half, retaining negative z (inversion in the plane).
  neg=h< -1.e-8
  p[neg]*=-1
 return p[m]@base(k).T
def bath(x,v,n,rs,sign,rho=.16,rin=None):
 rng=np.random.default_rng(rs)
 if rin is None:rin=np.linalg.norm(x,axis=1).max()+1.16
 gas=cloud(rng,rin,n,rho)
 w=vtemp(gas,rng.standard_normal(gas.shape),.25)*sign
 xx=np.vstack([x,gas]);vv=np.vstack([v,w])
 return xx,vv
def snap(x,v,ind):
 z=analyze(x[ind])['summary']
 return [z[k] for k in ['n','fcc','hcp','n_distinct_exposed']]+[[q['size'] for q in z['grains']]]
def run(name,x,v,old,dt=.004,stages=((225,.215,.62),(25,.055,.6)),out=path):
 steps=round(.24/dt);assert abs(dt*steps-.24)<1.e-9
 m=MD(x,v,dt);xx=[x];vv=[v];js=[0];stats=[];j=0
 for length,temp,alpha in stages:
  for i in range(length):
   j+=1;e0=m.E() if j==1 else eafter
   m.run(steps);u=m.get('v');e=m.E()
   # Internal cooling only. Original projects use unit masses for every atom.
   f=np.sqrt(1+alpha*(temp/T(u)-1)) if alpha else 1.
   w=u.mean(0)+(u-u.mean(0))*f if alpha else u
   if alpha:m.set('v',w)
   eafter=e+.5*((w*w).sum()-(u*u).sum())
   stats.append([j,f,T(u),temp,e0,e,eafter])
   if j%25==0 or i==length-1:
    xx.append(m.get('x'));vv.append(w);js.append(j)
 m.close();xx=np.array(xx);vv=np.array(vv)
 np.savez(out/(name+'.npz'),x=xx,v=vv,j=js,thermo=stats,dt=dt,old=old)
 return xx[-1],vv[-1]
def gen1(k,sign,kind,dt=.004,sz=1450,rho=.164):
 tag=f'p{k}{"p" if sign==1 else "m"}_{kind}'
 start=source(k,kind)
 if len(start):u=vtemp(start,np.random.default_rng(618+k).standard_normal(start.shape),.14)*sign
 else:u=np.empty_like(start)
 x,v=bath(start,u,sz,92610+k,sign,rho,4.86)
 x,v=run(tag,x,v,len(start),dt)
 cc=comps(x);p=cc[0]
 print(tag,snap(x,v,p),'old',sum(p<len(start)),len(cc),flush=True)
def impulse(x,a=2.15):
 n=np.array([1,.2,.1]);n=n/np.linalg.norm(n)
 return dz(a*np.tanh((dz(x)@n)[:,None]/.65)*n)
def split(tag,a=2.15):
 d=np.load(path/(tag+'.npz'));x=d['x'][-1];v=d['v'][-1];pid=comps(x)[0]
 x=x[pid];v=v[pid];dv=impulse(x,a)
 x,v=run(tag+'-break',x,v+dv,len(x),float(d['dt']),[(40,0.,0.)])
 cc=comps(x,2.3);p=cc[:2]
 np.savez(path/(tag+'-ids.npz'),pid=pid,i0=p[0],i1=p[1],dv=dv)
 print(tag,'broken',len(cc),[snap(x,v,i)for i in p],flush=True)
if __name__=='__main__':
 k,s,kind=sys.argv[1:4];k=int(k);sgn=1 if s=='p' else -1
 gen1(k,sgn,kind,.002 if k>=10 else .004)
 if kind in ('twin','vac'): split(f'p{k}{s}_{kind}')
