"""Prospective challenge after inspecting raw, rot, shuffle, half and integer controls.
New gas realizations, same gas for A and B even across vacancy/twin and both signs
(except for velocity reversal between signs). No change to plane predictor or thresholds.
"""
from seam import *
folder=Path('data/newbath')
def prepare():
 folder.mkdir(exist_ok=True)
 rows=[dict(tag=r['tag'],n=int(r['incoming']),predict=int(int(r['incoming'])>0))for r in csv.DictReader(open(tab/'carrier.csv')) if r['kind']!='echo']
 assert len(rows)==32 and sum(r['predict']for r in rows)==10
 write('predict.csv',rows)
 for k in range(4):
  cores=np.vstack([cut(k,s,f,r)[0] for s,f,r in product('pm',['vac','twin'],[0,1])])
  rng=np.random.default_rng(9061971+k)
  xyz=rng.uniform(-12.,12.,(40000,3))
  rad=np.linalg.norm(xyz,axis=1);xyz=xyz[(rad<12.)&(rad>5.8)]
  xyz=xyz[cKDTree(cores).query(xyz)[0]>1.14]
  ids=[];good=np.ones(len(xyz),bool);nb=cKDTree(xyz).query_ball_tree(cKDTree(xyz),1.04)
  for j in range(len(xyz)):
   if good[j]:
    ids.append(j);good[nb[j]]=False
    if len(ids)==1250:break
  assert len(ids)==1250
  gas=xyz[ids];vv=vtemp(gas,rng.normal(size=gas.shape),.25)
  np.savez(folder/f'gas{k}.npz',x=gas,v=vv)
def experiment(t):
 k=int(t[1]);s=t[2];f=t.split('_')[1];r=int(t.split('_')[2])
 x,v=cut(k,s,f,r);n=len(x)
 g=np.load(folder/f'gas{k}.npz')
 x=np.vstack([x,g['x']]);v=np.vstack([v,g['v']*(1 if s=='p' else -1)])
 run(t,x,v,n,dt=.004,stages=((250,.222,.62),(25,.055,.6)),out=folder)
def evaluate():
 out=[]
 for a in csv.DictReader(open(tab/'predict.csv')):
  t=a['tag'];k=int(t[1]);pt='p'+t[1:].rsplit('_',2)[0];r=int(t.split('_')[2])
  x0,_,x,_,n=loaded(pt);A=fit(x0[:n],x[:n]);c=x[:n].mean(0)-x0[:n].mean(0)@A
  ids=np.load(path/(pt+'-ids.npz'));q=x[ids['pid'][ids['i'+str(r)]]]
  z=np.load(folder/(t+'.npz'));m=int(z['old']);y=z['x'][-1]
  B=fit(q,y[:m]);d=y[:m].mean(0)-q.mean(0)@B
  result=section(y,m,comps(y)[0],A@B,c@B+d,base(k))[0]
  out.append(dict(**a,**result,hit=int(result['sided']>0)))
 write('newbath.csv',out)
 for v in ['1','0']:
  sub=[r for r in out if r['predict']==v]
  print('Predicted',v,len(sub),sum(r['hit']for r in sub),sum(r['cluster']>=3 for r in sub),sum(r['allShell']>=3 for r in sub))
  print('exceptions',[r['tag'] for r in sub if r['hit']!=int(v)])
if __name__=='__main__':
 if len(sys.argv)==1:
  prepare()
  def call(t):
   subprocess.check_call([sys.executable,__file__,t])
  with ThreadPoolExecutor(7) as pool:list(pool.map(call,[a['tag'] for a in csv.DictReader(open(tab/'predict.csv'))]))
  evaluate()
 elif sys.argv[1]=='analyze':evaluate()
 else: experiment(sys.argv[1])
