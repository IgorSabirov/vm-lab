"""Replay actual blocks. Keep identities, not just the shape. Serial frame checks."""
from evaluation import *
import hashlib
def replay(q):
 d=np.load(q);ini,vel=d['x'][0],d['v'][0];dt=float(d['dt']);fac=d['thermo'][:,1];m=MD(ini,vel,dt)
 known={int(j):v for j,v in zip(d['j'],d['x'])}
 yield 0,ini
 for j,r in enumerate(fac,1):
  m.run(round(.24/dt));x=m.get('x');v=m.get('v')
  if r!=1.:
   c=v.mean(0);v=c+(v-c)*r;m.set('v',v)
  if j in known:assert np.array_equal(known[j],x)
  yield j,x
 m.close()
def contacts(z,ix):
 return cKDTree(z).query(z[ix],13)[1][:,1:]
def timeline(tag,key):
 p,j,x,y,v,h,bb=get(tag);rec,_,anchors,M,c,base,link=source_info(tag)
 fresh=set(map(int,rec['new2ids'].split()));ids=np.array(sorted(fresh&base))
 n=len(y);tape=[]
 for stage in ['break','growth']:
  b=stage=='break';path=Path('cases/'+tag+'.npz') if b else G/f'{tag}_{key}.npz'
  I=j[ids] if b else ids
  for step,z in replay(path):
   if step==0:initial=contacts(z,I)
   co=contacts(z,I);edges=np.array([len(set(a)&set(q))for a,q in zip(co,initial)])
   if b:
    U,o,err=reg(x,z[j],anchors,F['raw_U'],F['raw_o'])
    a,nn,dd,r=find(z,0,U,o,sel=np.arange(len(z)));nn=set()
   else:
    U,o,err=reg(y,z[:n],anchors,M,c)
    a,nn,dd,r=find(z,n,U,o,sel=np.arange(len(z)))
   L=connected(z,a,set(I));new=L&nn
   tape.append(dict(stage=stage,step=step,time=round(step*.24,4),RMS=RMS(err),centers=len(set(I)&a),identical=sum(edges==12),edges=edges.sum(),cluster=biggest(z,new),deep=0 if b else len(dd&L),ids=fields(set(I)&a),new=fields(new),hash=hashlib.sha256(z.tobytes()).hexdigest()))
   if step%50==0:print(stage,step,tape[-1]['centers'],flush=True)
 writeout('time_'+tag+'_'+key,tape)
if __name__=='__main__':timeline(*sys.argv[1:])
