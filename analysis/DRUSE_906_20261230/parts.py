"""Dispatch independent trajectories. Each worker starts without archived numerical files."""
import os,sys,subprocess as sp,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from materialize import spec
root=Path(__file__).resolve().parent
a,b,c='Druse_906','Druse_G3_906','Druse_Cycles_906'
def run(*args):sp.run([str(q) for q in args],check=True)
def py(code,*args):run(sys.executable,'code/'+code+'.py',*args)
def parallel(args,func=py):
 with ThreadPoolExecutor(4) as pool:list(pool.map(lambda v:func(*v),args))
def seeds():
 os.chdir(root/a)
 run('bash','main.sh')
 py('pulsecheck')
 sys.path.insert(0,str(root/a/'code'))
 import nextgen,newbath
 for k,r in product(range(4),range(2)):nextgen.fresh(k,r)
 newbath.prepare()
 os.chdir(root/c)
 py('inputs','../'+a)
def daughters(k):
 os.chdir(root/a)
 Path('data/half').mkdir(exist_ok=True,parents=True)
 sign,r=[('m',1),('p',0),('m',0),('m',0)][int(k)]
 parallel([('nextgen',k,s,f,i,m) for m,f,s,i in product(['raw','rot','shuffle','empty'],['twin','vac'],'pm',range(2)) if f=='twin' or m!='empty'])
 parallel([('half',f'd{k}{sign}_{f}_{r}_raw') for f in ['twin','vac']]+[('newbath',f'd{k}{s}_{f}_{i}_raw')for s,f,i in product('pm',['vac','twin'],range(2))])
 if k=='0':py('reverse')
def echo():
 os.chdir(root/a);Path('data/echo').mkdir(exist_ok=True,parents=True)
 parallel([('bash','pilots.sh'),(sys.executable,'code/exact.py')],run)
def third():
 os.chdir(root/b)
 run(sys.executable,'bootstrap.py','../'+a)
 os.chdir('g3');run('bash','replay.sh','simulate')
 shutil.copyfile(b+'.html','../'+b+'.html')
def cycle(tag):
 os.chdir(root/c)
 import numpy as np
 current=[tag]
 for depth in range(4):
  parallel([('run','one',t)for t in current])
  new=[]
  for t in current:
   with np.load('data/'+t+'/run.npz')as z:new.extend(t+str(i)for i,n in enumerate(z['sizes'])if n>=40)
  current=new
 tasks=[('backward',tag,'all')]if tag in ('0p','0m')else []
 if tag=='2p':tasks.extend(('refine',t)for t in ['2p','2p0','2p01','2p010'])
 tasks.extend(('probe',p.parent.name)for p in sorted(Path('data').glob(tag+'*/run.npz')))
 parallel(tasks)
def collect(task,dest):
 for name in spec():
  src=root/name
  if not src.is_file():continue
  if task.startswith('d')and not (name.startswith(a+'/data/')and src.name.startswith(task)):continue
  if task=='echo' and not name.startswith((a+'/trials/',a+'/data/echo/')):continue
  if task=='third' and not name.startswith(b+'/'):continue
  if task.startswith('cycle')and (not name.startswith(c+'/')or name.startswith(c+'/input/')):continue
  f=dest/name;f.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src,f)
def analyze():
 os.chdir(root/a)
 for code in ['frames','points','build']:py(code)
 run(sys.executable,'check.py')
 os.chdir(root/c);py('report');run('bash','replay.sh','check')
 os.chdir(root/b/'g3');run(sys.executable,'verify.py')
if __name__=='__main__':
 task=sys.argv[1]
 if task=='clean':
  for name in spec():(root/name).unlink(missing_ok=True)
 elif task=='analyze':analyze()
 elif task=='collect':collect(sys.argv[2],Path(sys.argv[3]).resolve())
 elif task=='seeds':seeds()
 elif task=='echo':echo()
 elif task=='third':third()
 elif task.startswith('cycle'):cycle(task[5:])
 elif task.startswith('d'):daughters(task[1:])
 else:raise ValueError(task)
