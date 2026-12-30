"""A sign change in the *difference of Li corrections* at fixed heat-on amplitudes."""
from pathlib import Path
import argparse,os,sys,csv,subprocess,tempfile
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
p=argparse.ArgumentParser()
p.add_argument('--source',type=Path,default=Path(__file__).resolve().parent.parent/'Nu_906')
p.add_argument('--out',type=Path,default=Path(__file__).resolve().parent)
args=p.parse_args()
root=args.source.resolve();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
def worker(config):
 q,scheme,table=config
 from scipy.optimize import brentq
 import numpy as np
 import core as c
 z=np.load(root/'results/weak.npz')
 a,b='MH','VQMH_neff'
 def contrast(x,y):return 1e6*np.log(y[2]/x[2])
 def get(name,weak,h=1):return c.solve(name,q=q,scheme=scheme,table=table,heat=h,weak=weak)
 @lru_cache(None)
 def val(alpha):
  def one(k):return get(k,(1-alpha)*z[k+'__electron']+alpha*z[k+'__spec'])
  return contrast(one(a),one(b))
 rows=[]
 for typ in ['id','selfid']:
  r=z['zero__'+typ]
  base=contrast(get(a,r,0),get(b,r,0))
  def f(v):return val(v)-base
  low=f(0);high=f(1)
  if low*high<0:
   x=brentq(f,0,1,xtol=2e-6);err=f(x)
  else:x=err=''
  rows.append(dict(q=q,scheme=scheme,table=table,instant=typ,id_contrast=base,alpha0=low,alpha1=high,root=x,residual=err))
 return rows
if __name__=='__main__':
 with tempfile.TemporaryDirectory()as d:
  work=Path(d)/'work'
  subprocess.run([sys.executable,'-B',root/'prepare.py',work],check=True)
  cur=Path.cwd();os.chdir(work)
  sys.path.insert(0,str(root))
  with ProcessPoolExecutor(max_workers=int(os.getenv('JOBS',3))) as pool:
   rows=[r for rows in pool.map(worker,[(1600,'A','L'),(3200,'A','L'),(3200,'R','L'),(3200,'A','R')])for r in rows]
  os.chdir(cur)
 with (out/'roots.csv').open('w')as h:
  w=csv.DictWriter(h,list(rows[0]),lineterminator='\n')
  w.writeheader();w.writerows(rows)
 print('Li crossing checks',len(rows))
