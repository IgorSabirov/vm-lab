"""Compute only prefixes required by the chosen samples, in depth-first order."""
import sys,time,csv
from pathlib import Path
import numpy as np
from loop import MD,init,wrap,L,origin,other,free
from rings import shots,tick
def reflect(x,v):
 r=wrap(x[origin]-x[other])
 e=r/np.linalg.norm(r)
 d=float((v[origin]-v[other])@e)
 w=v.copy()
 w[origin]-=d*e
 w[other]+=d*e
 assert np.max(abs(w[origin]+w[other]-v[origin]-v[other]))<1e-11
 assert abs(np.sum(v[[origin,other]]**2)-np.sum(w[[origin,other]]**2))<1e-11
 return d,w,L/2-max(abs(r))
def needed(group,s,k):
 # Before the next eligible encounter both branches follow unmodified G.
 for z,j in group:
  for _ in range(k,17):
   z,_,a=tick(z,s,j,False)
   if a:return True
 return False
def run(seed,s,rate,out):
 start=time.monotonic()
 out.mkdir(exist_ok=True,parents=True)
 md=MD(1/rate)
 counter=0
 def walk(idx,x,v,group):
  nonlocal counter
  k=idx.bit_length()
  if s>0:x,v,_=free(md,x,v,s)
  d,w,gap=reflect(x,v)
  counter+=1
  if counter%500==0:
   f.flush()
   print(seed,s,rate,counter,time.monotonic()-start,flush=True)
  rw.writerow([idx,k,len(group),d,gap])
  if k==16:return
  sub=[[],[]]
  for z,j in group:
   z,_,bit=tick(z,s,j,-s*d<0)
   sub[bit].append((z,j))
  for bit,y in enumerate((v,w)):
   child=2*idx+bit
   if sub[bit] or child==(1<<k):
    if rate==2048 and child!=1<<k and k>=10 and not needed(sub[bit],s,k+1):
     continue
    if s<0:
     xp,yp,_=free(md,x,y,s)
    else:xp,yp=x,y
    walk(child,xp,yp,sub[bit])
 with (out/f'tree_{seed}_{s}.csv').open('w') as f:
  rw=csv.writer(f,lineterminator='\n')
  rw.writerow('prefix k count d gap'.split())
  walk(1,*init(seed,1,1),[(w,j)for p,w,j in shots()])
 md.close()
 print('DONE',seed,s,rate,counter,time.monotonic()-start,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:4]),Path(sys.argv[4]))
