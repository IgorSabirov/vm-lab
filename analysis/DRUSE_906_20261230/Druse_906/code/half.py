"""Step sensitivity at fixed incoming full fragment and identical new vapor. Exploratory subset (not a second independent ensemble)."""
from seam import *
import subprocess
dest=Path('data/half')
def half(t):
 x,v,_,_,m=loaded(t)
 run(t,x,v,m,dt=.002,stages=((250,.222,.62),(25,.055,.6)),out=dest)
def check(t):
 k=int(t[1]);pt='p'+t[1:].rsplit('_',2)[0];r=int(t.split('_')[2])
 x0,_,x,_,n=loaded(pt);A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
 ids=np.load(path/(pt+'-ids.npz'));pid=ids['pid'];ix=ids['i'+str(r)]
 q=x[pid[ix]]
 z=np.load(dest/(t+'.npz'));m=int(z['old']);y=z['x'][-1];q0=z['x'][0,:m]
 B=fit(q,y[:m]);d=y[:m].mean(0)-q.mean(0)@B
 sel=comps(y)[0]
 a=section(y,m,sel,A@B,c@B+d,base(k))[0]
 C=fit(q0,y[:m]);cur=y[sel[sel>=m]]@C.T
 a.update(tag=t,dt=.002,size=len(sel),q_own=qsim(scores(q0)[0],scores(cur)[0]))
 return a
if __name__=='__main__':
 dest.mkdir(exist_ok=True)
 if len(sys.argv)>1:half(sys.argv[1])
 else:
  ts=[f'd{w}_{f}_{r}_raw' for w,r in [('1p',0),('3m',0),('0m',1),('2m',0)]for f in ['twin','vac']]
  def call(t):subprocess.check_call([sys.executable,__file__,t])
  with ThreadPoolExecutor(4)as pool:list(pool.map(call,ts))
  write('half.csv',[check(t)for t in ts])
