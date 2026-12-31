"""Check two consecutive replacements, reading the pre-growth and post-growth positions directly."""
from phase import P,frame,polar,compare,source
from pathlib import Path
import csv,numpy as np
OUT=P/'out'
def save(name,rows):
 with (OUT/(name+'.csv')).open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def trajectory():
 z=np.load(P/'in/2m100.npz');g=np.load(P/'patch/8.10_-1_0.004.npz')
 ids=g['ids'];X=g['X'];x=X[0,:len(ids)];y=X[-1]
 old=z['y'];m=len(z['x'])
 assert np.array_equal(ids,np.flatnonzero((np.arange(len(old))>=m)&(np.linalg.norm(old-old[1260],axis=1)<8.1)))
 assert len(ids)==311 and np.array_equal(x,-(old[ids]-old[ids].mean(0)))
 assert np.array_equal(ids[[150,229,282]],[1260,1473,1606])
 return x,y,ids,X
def read_chain(name,condition,key):
 with (OUT/(name+'.csv')).open() as f:r=next(q for q in csv.DictReader(f) if condition(q))
 return np.array([list(map(int,t.split('/'))) for t in r[key].split()])
def g5path():
 return read_chain('patch_targets',lambda r:r['radius']=='8.1' and r['dt']=='0.004' and r['sign']=='-1' and r['c']=='1341' and r['a']=='722' and r['b']=='1042','local_path')
def fit(a,b,c,mode):
 guide=np.argsort(np.linalg.norm(a-a[c],axis=1))[1:13] if mode=='local' else np.arange(len(a))
 A=a[guide];B=b[guide]
 return (a-A.mean(0))@polar((A-A.mean(0)).T@(B-B.mean(0)))+B.mean(0)
def audit(stage,x,y,k,mode):
 m=len(x);r=k[0,0];target=k[-1,0]
 assert np.all(k[0]<m) and np.all(k[-1]>=m)
 edges=np.linalg.norm(np.diff(y[k],axis=0),axis=2)
 assert edges.max()<1.35
 dist=np.linalg.norm(y[k[-1],None]-y,axis=2)
 shell=np.unique(np.argsort(dist,axis=1)[:,:13])
 assert np.min(shell)>=m and dist[:,:m].min()>2.30
 shell_min=np.linalg.norm(y[shell,None]-y[:m],axis=2).min()
 print(stage,'IDs',k.tolist(),'max edge',edges.max(),'stencil',len(shell),shell.tolist(),'min d',dist[:,:m].min(),shell_min)
 for method in ['global','local','endpoint']:
    q=fit(x,y,r,method) if method!='endpoint' else y
    B,n,_=frame(q,r);n*=np.sign(n@(q[k[0,1]]-q[r]))
    sides=((y[k[:,1:]]-y[k[:,0:1]])@n)*np.array([1,-1])
    vals=compare(B,n,y[target]-q[r])
    print(method,'min flank',sides.min(),'max height',abs((y[k[:,0]]-q[r])@n).max(),vals)
    for j,(i,a,b) in enumerate(k):
        records.append(dict(stage=stage,mode=method,index=j,c=i,a=a,b=b,old_count=int((k[j]<m).sum()),
            min_flank=sides[j].min(),min_to_old=np.linalg.norm(y[k[j],None]-y[:m],axis=2).min(),
            max_step=edges[j-1].max() if j else 0,**compare(B,n,y[i]-q[r])))
if __name__=='__main__':
 records=[];history=[]
 x,y=source('2m100','','')
 k=read_chain('targets',lambda r:r['tag']=='2m100' and r['c']=='1260' and r['a']=='1473' and r['b']=='1606','route')
 audit('G4',x,y,k,'global')
 x,y,ids,X=trajectory();k=g5path()
 audit('G5',x,y,k,'local')
 assert set(ids[k[0]])=={1260,1473,1606}
 save('double_routes',records)
 for j,Y in enumerate(X):
    for i in k[0]:
        nn0=np.argsort(np.linalg.norm(x-x[i],axis=1))[1:13]
        nn=np.argsort(np.linalg.norm(Y-Y[i],axis=1))[1:13]
        d=np.linalg.norm(Y[nn]-Y[i],axis=1)
        history.append(dict(t=j*6,id=i,initial_id=ids[i],common12=len(set(nn)&set(nn0)),
                new12=(nn>=len(x)).sum(),d12=d[-1],d_mean=d.mean()))
 save('double_snapshots',history)
 for i in k[0]:
    print(i,'common12',[r['common12'] for r in history if r['id']==i])
