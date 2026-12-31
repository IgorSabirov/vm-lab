import sys,csv,time,hashlib,numpy as np
from pathlib import Path
from scipy.spatial import cKDTree
from concurrent.futures import ProcessPoolExecutor
from LJfast.md import run
from relief import largest
C=Path('data');I=Path('inputs');O=Path('results')
def rows(path):
    with open(path) as f:return list(csv.DictReader(f))
def write(p,rr):
    with open(O/(p+'.csv'),'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
roots={r['tag']:float(r['E']) for r in rows(I/'gaps.csv')}
def names():return [f'{tag}_{i}' for tag in roots for i in range(4)]
def source(tag):return np.load(I/('gap_'+tag+'.npy'))/2**40
def rand(name,s=0,k=0):
    tag,j=name.split('_')
    return np.random.default_rng([5906906,int(tag[1:]),int(j),s,k])
def temp(x,v,t):
    c=x-x.mean(0);v=v-v.mean(0);M=c.T@c
    v-=np.cross(np.linalg.solve(M.trace()*np.eye(3)-M,np.cross(c,v).sum(0)),c)
    return v*np.sqrt(t*(3*len(v)-3)/(v*v).sum())
def energy(x):
    i,j=cKDTree(x).query_pairs(2.30,output_type='ndarray').T
    r=np.linalg.norm(x[i]-x[j],axis=1);a=2.3
    return np.sum(4*(r**-12-r**-6)-4*(a**-12-a**-6)-(r-a)*24*(a**-7-2*a**-13))
def feed(x,rng,num=1450):
    body=x[largest(x)];center=body.mean(0)
    ri=np.linalg.norm(body-center,axis=1).max()+1.50
    ro=(ri**3+3*num/(4*np.pi*.164))**(1/3)
    p=rng.uniform(-ro,ro,(80000,3));r=np.linalg.norm(p,axis=1)
    p=p[(r<ro)&(r>ri)]+center;p=p[cKDTree(x).query(p)[0]>1.04]
    mask=np.ones(len(p),bool);tree=cKDTree(p);ids=[]
    for i,v in enumerate(p):
        if mask[i]:
            ids.append(i);mask[tree.query_ball_point(v,1.04)]=False
            if len(ids)==num:break
    assert len(ids)==num
    xyz=p[ids];return xyz,temp(xyz,rng.normal(size=xyz.shape),.25)
def initial(name):
    tag=name.split('_')[0];x=source(tag)
    v=temp(x,rand(name).normal(size=x.shape),2*(roots[tag]-energy(x))/(3*len(x)-3))
    g,u=feed(x,rand(name,1))
    assert abs(energy(x)+.5*(v*v).sum()-roots[tag])<1.e-8
    return np.vstack([x,g]),np.vstack([v,u])
def one(name):
    t=time.time();x,v=initial(name)
    X,V,th=run(x,v,save=10);ix=[0,5,25]
    np.savez(C/('g1_'+name+'.npz'),x=X[ix],v=V[ix],th=th)
    print(name,round(time.time()-t,2),flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(7) as ex:list(ex.map(one,names()))
