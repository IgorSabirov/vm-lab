"""Extend the frozen reverse-reaction control on two grids and a coarse check."""
import sys,os
sys.path[:0]=['../..',os.getcwd()]
import probe as p
import numpy as np
from itertools import product
from concurrent.futures import ProcessPoolExecutor
p.OUT=p.Path('../../../results')
def run(arg):
    tab,m,q=arg
    out=[]
    un=p.solve(m,1.,q,tab,log=False)[1]
    for T in [46,50,55,60,61,64,67,70,75,80,85,90,100,110,120,122,140,160,200]:
        ref=np.full((2,72),float(T))
        k=dict(table=tab,mask=m,q=q,T=T)
        def get(mode,log=False):return p.solve(m,1.,q,tab,mode=mode,ref=ref,log=log)
        v=get(5)[1]
        try:
            a,u,*_=get(4,True)
            z=1e6*np.log(u[:3]/v[:3])
            assert np.all(np.isfinite(z)) and u[4]<1e-8
            j=a[2::3]; ab=j[j[:,1]<T*.001,10:18]
            out.append(dict(**k,ok=1,D=z[0],Y=z[1],Li=z[2],D5=u[0],Yp=u[1],Li10=u[2],D5_ref=v[0],Yp_ref=v[1],Li10_ref=v[2],Li_direct=u[7],Be7=u[8],mass=u[4],minimum=ab.min(),mesh=max(abs(1e6*np.log(v[:3]/un[:3])))))
        except (AssertionError, ValueError) as err:
            print(k,'fail',str(err)[:80],flush=True);out.append(dict(**k,ok=0))
    print(arg,out[-1].get('D'),flush=True);return out
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('HOT_JOBS','2'))) as pool:
        p.write('hot',[r for g in pool.map(run,product('LR',[0,4],[800,1600,3200]))for r in g])
