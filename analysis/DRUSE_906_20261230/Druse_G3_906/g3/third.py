from spots import *
G=Path('growth')
family=[f'{a}-{s}'for a in ['raw-042-010','raw-053-060','sister-042-010','raw-042-060']for s in 'pm']
def bath(tags,key,seed,n=950):
 z=np.vstack([get(t)[3] for t in tags]);tree=cKDTree(z)
 rng=np.random.default_rng(seed)
 a=rng.uniform(-10.5,10.5,(24500,3));a=a[np.linalg.norm(a,axis=1)<10.5];a=a[tree.query(a)[0]>1.14]
 ids=[];good=np.ones(len(a),bool);nb=cKDTree(a).query_ball_tree(cKDTree(a),1.04)
 for j in range(len(a)):
  if good[j]:
   ids.append(j);good[nb[j]]=False
   if len(ids)==n:break
 assert len(ids)==n
 gas=a[ids];vv=vtemp(gas,rng.normal(size=gas.shape),.25)
 np.savez(G/f'bath{key}.npz',x=gas,v=vv,seed=seed,tags=tags)
def one(tag,k,key,mode):
 sg=1 if tag.endswith('p') else -1
 if tag.startswith('blank'):y=np.empty((0,3));v=y
 else:
  p,j,_,y,v,_,b=get(tag)
  assert len(y)>=40 and not np.any(b==0)
 d=np.load(G/f'bath{key}.npz');n=len(y)
 X=np.vstack([y,d['x']]);V=np.vstack([v,sg*d['v']])
 if mode=='mix': V[:n]=np.random.default_rng(3017+int(key)).permutation(v)
 dt=.002 if mode=='half'else .004
 alpha=.30 if mode=='weak'else .62
 end,w=run(f'{tag}_{k}',X,V,n,dt=dt,stages=((250,.222,alpha),(25,.105 if mode=='warm'else .055,.6)),out=G)
 print(tag,k,n,len(comps(end)[0]),flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:
  for key in range(4):bath(family,key,306120+key)
 else:one(*sys.argv[1:])
