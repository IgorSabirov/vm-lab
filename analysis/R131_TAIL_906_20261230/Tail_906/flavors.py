"""Attribution inside the linear spectral-distortion integrals. No chemical potential is imposed."""
import sys,subprocess,tempfile,os
from pathlib import Path
import csv,numpy as np
from concurrent.futures import ProcessPoolExecutor
src=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir(exist_ok=True,parents=True)
tmp=tempfile.TemporaryDirectory()
work=Path(tmp.name)/'work'
subprocess.run([sys.executable,'-B',src/'prepare.py',work],check=True)
os.chdir(work)
sys.path[:0]=[str(src),str(work)]
from scan import *
T,d=loadcurves(src/'results/weak.npz')
def saveout(name,rows):
 with (out/(name+'.csv')).open('w',newline='')as f:
    w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def split(m):
 a=d[m]
 ratio=a['tr'][:,3];x=T
 ctx=W._build_rate_context([x,x*ratio],Config(True))
 W._GL_NODES,W._GL_WEIGHTS=np.polynomial.legendre.leggauss(160)
 ze,_,interp,coeff,_=getshape(T)
 groups={}
 for label,sign in [('nu',1),('bar',-1)]:
    def dfd(en,xt,z,sgn):
        # np, positive energy = incoming neutrino. np, negative = outgoing
        # antineutrino. In the reverse direction the labels interchange.
        u=np.abs(en)*z;y=u*ze[:,None];fg=expit(-u)
        r=(1+interp(y))*expit(-y)-fg-coeff[:,None]*u*fg*(1-fg)
        active=(y>=Y[0])&(y<=Y[-1])&(T[:,None]>=TT[-1])&(sgn*en*sign>0)
        return np.where(active,np.sign(en)*r,0.)
    dfd.vectorized=True
    groups[label]=np.stack([W._L_SD_CCR(ctx,x*K,j,dfd) for j in [1,-1]],axis=1)/fn()/TAU
 both=groups['nu']+groups['bar']
 # Add both terms BEFORE applying the original tiny inverse-rate floor.
 raw=(physics(T,ratio,160)+thermal(T))/TAU
 def clip(z):return np.maximum(z,1.e-25)
 err=np.max(abs(clip(raw+both)-a['spec'])/np.maximum(a['spec'],1.e-20))
 assert np.max(abs(clip(raw)-a['electron'])/np.maximum(a['electron'],1e-20))<1.e-9
 assert err<1.e-9,(m,err)
 assert np.min(raw+groups['bar'])>-1e-18 and np.min(raw+groups['nu'])>-1e-18
 rows=[]
 for q,scheme in [(1600,'A'),(3200,'A'),(3200,'R')]:
    def s(w):return solve(m,q=q,scheme=scheme,weak=w)
    b,c,n,k=[s(v)for v in [a['electron'],a['spec'],clip(raw+groups['nu']),clip(raw+groups['bar'])]]
    nu=delta(n,b);bar=delta(k,b);full=delta(c,b);I=full-nu-bar
    rows.append(dict(name=m,q=q,scheme=scheme,rate_rel_max=err,**vec(nu,'nu_'),**vec(bar,'bar_'),**vec(I,'mix_'),**vec(nu+I/2,'sym_nu_'),**vec(bar+I/2,'sym_bar_'),**vec(full,'shape_')))
 return rows,groups
with ProcessPoolExecutor(int(os.getenv('FLAVOR_JOBS','2')))as pool:
 items=list(pool.map(split,list(sc)))
saveout('flavors',[row for rows,g in items for row in rows])
np.savez_compressed(out/'sd_rates.npz',T=T,**{m+'_'+label:x for m,(rows,g)in zip(sc,items)for label,x in g.items()})
