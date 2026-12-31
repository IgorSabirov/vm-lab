"""Post-hoc displacement controls with equal-size distant neighbourhoods."""
from phase import P,source,frame,L
from scipy.spatial import cKDTree
from functools import lru_cache
import itertools,numpy as np,csv
@lru_cache(maxsize=4)
def neighborhoods(tag,sg,step):
 x,y=source(tag,sg,step)
 d,ii=cKDTree(x).query(x,14)
 rc=(1+np.sqrt(2))/2*d[:,1:13].mean(axis=1)
 ok=(d[:,12]<=1.35)&(d[:,12]<rc)&(d[:,13]>rc)
 ids=ii[:,1:13]
 fresh=cKDTree(y).query(y[:len(x)],13)[1][:,1:]
 stable=(np.sort(ids,axis=1)==np.sort(fresh,axis=1)).all(1)
 xx=x[ids];yy=y[ids];a=xx.mean(axis=1);b=yy.mean(axis=1)
 A=xx-a[:,None,:];B=yy-b[:,None,:]
 U,_,V=np.linalg.svd(A.transpose(0,2,1)@B)
 U[:,:,-1]*=np.sign(np.linalg.det(U@V))[:,None]
 R=U@V
 shift=b-(a[:,None,:]@R)[:,0,:]
 return x,y,ii[:,:13],ok,stable,R,shift
def h(tag,sg,step,root,c,ret):
 x,y,ids,ok,stable,R,shift=neighborhoods(tag,sg,step)
 B,n,_=frame(x,root)
 distance=np.linalg.norm(x-x[root],axis=1)
 mask=ok&(distance>2.30)&~np.isin(ids,ids[root]).any(axis=1)
 # inverse rigid transformations take the same endpoint to original local coordinates
 disp=((y[c]-shift)[:,None,:]@R.transpose(0,2,1))[:,0,:]-x[root]
 coeff=disp@B.T@np.linalg.inv(B@B.T)
 delta=coeff[:,None,:]-np.array([0.,1/3,-1/3])[None,:,None]
 delta-=np.rint(delta)
 offsets=np.array(list(itertools.product(range(-1,2),repeat=2)))
 gaps=np.linalg.norm((delta[:,:,None,:]-offsets)@B,axis=3).min(axis=2)
 hit=gaps[:,0]<gaps[:,1:].min(axis=1)
 assert abs(float(ret['A'])-gaps[root,0])<1.e-8
 assert bool(int(ret['A_first']))==hit[root] and stable[root]==(int(ret['shared12'])==12)
 info=dict(stage=ret['stage'],tag=tag,sg=sg,dt=step,cut=ret['cut'],root=root,c=c,own=int(hit[root]),same12=int(stable[root]))
 for name,sel in [('remote',mask),('stable',mask&stable)]:
    info[name+'_n']=int(sel.sum());info[name+'_hits']=int(hit[sel].sum())
    info[name+'_mean']=hit[sel].mean() if sel.any() else ''
 return info
records=[]
for r in csv.DictReader((P/'out/phase.csv').open()):
 if r['method']=='local12':records.append(h(r['tag'],r['sg'],r['dt'],int(r['root']),int(r['c']),r))
with (P/'out/matched.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n');w.writeheader();w.writerows(records)
for stage,cut in sorted({(r['stage'],r['cut']) for r in records}):
 g=[r for r in records if r['stage']==stage and r['cut']==cut and r['dt'] in ('','0.004')]
 if not g:continue
 print(stage,cut,len(g),'distinct roots',len({(r['tag'],r['sg'],r['root']) for r in g}),'stable',sum(r['same12'] for r in g))
 for key in ['remote','stable']:
    u=[r for r in g if r[key+'_n']]
    print(key,len(u),'own',sum(r['own'] for r in u),'remote',np.mean([r[key+'_mean'] for r in u]) if u else 'none')
