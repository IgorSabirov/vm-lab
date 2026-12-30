from engine import *
import sys
tar,rho,ts=map(float,sys.argv[1:4]);rs=int(sys.argv[4]);x0=seed()
x,v=prep(x0,1000,rs,rho)
md=MD(x,v);st=time.time()
print('seed',len(x0),flush=True)
for j in range(1,201):
 md.run(60);v=md.get('v');tt=T(v)
 md.set('v',v*np.sqrt(1+ts*(tar/tt-1)))
 if j in (15,35,60,100,150,200):
  x=md.get('x');cc=comps(x);Q,C=q6(x);print(j,tt,md.E()/len(x),[len(u)for u in cc[:6]],(C>=7).sum(),(C[len(x0):]>=7).sum(),np.linalg.norm(x,axis=1).max(),time.time()-st,flush=True)
  np.savez(f'trials/p{tar}_{rho}_{ts}_{j}.npz',x=x,v=md.get('v'))
md.close()
