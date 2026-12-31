from extract import *
from start import temp, energy, run
from grains import _polar
from relief import largest
from detect import centers
import hashlib,time,os
from concurrent.futures import ProcessPoolExecutor
from itertools import product
ROOTS=['0m','0p','1m','1p','2m','2p','3m','3p']
def build():
    for tag in ROOTS:
        v=extract(read(tag))
        assert len(v['ix'])==79 and [len(look(y)[5]) for y in v['x']]==[7,0,0,7]
        np.savez('inputs/'+tag+'.npz',**v)
def gas(rng,rin=4.15,num=1450):
    ro=(rin**3+3*num/(4*np.pi*.164))**(1/3)
    p=rng.uniform(-ro,ro,(80000,3));r=np.linalg.norm(p,axis=1)
    p=p[(r<ro)&(r>rin)]
    tree=cKDTree(p);mask=np.ones(len(p),bool);ids=[]
    for i,x in enumerate(p):
        if mask[i]:
            ids.append(i);mask[tree.query_ball_point(x,1.04)]=False
            if len(ids)==num:break
    assert len(ids)==num
    g=p[ids]
    return g,temp(g,rng.normal(size=g.shape),.25)
def init(tag,b,j,seed=3112906):
    w=np.load('inputs/'+tag+'.npz')
    rng=np.random.default_rng([seed,ROOTS.index(tag),b])
    g,u=gas(rng)
    xs=w['x'];m=len(xs[0])
    y=np.vstack([xs[j],g])
    es=np.array([energy(np.vstack([x,g])) for x in xs])
    v=temp(xs[j],rng.normal(size=(m,3)),.055+2*(es.mean()-es[j])/(3*m-3))
    return y,np.vstack([v,u]),m,w['n']
def fit(X,Y):
    a=X.mean(0);b=Y.mean(0);Q=_polar((Y-b).T@(X-a));d=a-b@Q
    return Q,d,np.sqrt(np.mean(((Y@Q+d-X)**2).sum(1)))
def reg(X,Y,ids):
    return fit(X[ids],Y[ids])
def ids(i):return ' '.join(map(str,i))
def connected(y,ii):
    if len(ii)<2:return len(ii)
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial.distance import cdist
    return int(np.bincount(connected_components(cdist(y[ii],y[ii])<=1.35,directed=False)[1]).max())
def measure(y,n,R,d,m=0):
    k,A,tr,N,e,ind,normal=look(y)
    pos=y@R+d;z=pos@n
    def sel(ix,u,angle=12,h=.55,delta=0):
        return ix[(np.abs(u@R@n)>=np.cos(np.deg2rad(angle)))&(np.abs(z[ix]-delta)<=h)&(ix>=m)]
    i=sel(ind,normal);p=i-m
    D=dict(Y=len(i),event=int(len(i)>=3),links=connected(y,i),Y8=len(sel(ind,normal,8)),Y16=len(sel(ind,normal,16)),
           offsetM=len(sel(ind,normal,delta=-1.8)),offsetP=len(sel(ind,normal,delta=1.8)),thin=len(sel(ind,normal,h=.35)),
           broad=len(sel(ind,normal,h=.75)),d3=len(sel(*centers(tr,N,e,3))),d12=len(sel(*centers(tr,N,e,12))),
           anyD=sum(ind>=m),fcc=sum(k[m:]==1),hcp=sum(k[m:]==2),body=len(largest(y[m:])),pids=ids(sorted(p)))
    if m:
        dist=cKDTree(y[:m]).query(y[i])[0]
        D.update(far=sum(dist>2.3),fresh=sum(dist>1.4),farids=ids(sorted(p[dist>2.3])),oldD=sum(ind<m))
    else:D.update(far='',fresh='',farids='',oldD='')
    return D
def savecsv(name,rr):
    with open(name,'w') as f:
        c=csv.DictWriter(f,fieldnames=rr[0]);c.writeheader();c.writerows(rr)
def process(arg):
    tag,b,j,dt,series=arg;pre=Path(os.environ.get('STATE','state'))/series;pre.mkdir(parents=True,exist_ok=True)
    t=time.time();x,v,m,n=init(tag,b,j)
    X,V,th=run(x,v,dt=dt,save=25)
    y=X[-1];z=y[m:];u=V[-1,m:]
    F,U,post=run(z,u,dt=dt,blocks=25,warm=0,alpha=0.,save=5)
    R,d,rms=fit(x[:m],y[:m]);a=largest(z)
    out=[]
    for ix,f in enumerate([y]+list(F)):
        if ix==0:Q,h,rms2=R,d,0.
        else:
            H,l,rms2=reg(z,f,a);Q,h=H@R,l@R+d
        out.append(dict(root=tag,b=b,j=j,dt=dt,phase=['pre','cut','r1','r2','r3','r4','final'][ix],rms=rms,rms2=rms2,
            E0=th[0,4],Kseed=.5*(v[:m]**2).sum(),drift=max(abs(post[:,5]-post[0,4]))/len(z),
            hash=hashlib.sha256(f.tobytes()).hexdigest(),**measure(f,n,Q,h,m if ix==0 else 0)))
    fn=f'{tag}_{b}_{j}'
    np.savez(pre/(fn+'.npz'),x=X,v=V[-1],F=F,U=U[-1],th=th,post=post)
    savecsv(pre/(fn+'.csv'),out)
    return out,round(time.time()-t,2)
def gather(series):
    pre=Path(os.environ.get('STATE','state'))/series;rr=[]
    for f in sorted(pre.glob('*.csv')):
        with open(f) as h:rr.extend(csv.DictReader(h))
    if rr:savecsv('results/'+series+'.csv',rr)
def jobs(series):
    if series=='base':return [(tag,b,j,.004,series) for b,tag,j in product(range(6),ROOTS,range(4))]
    if series in ('half','quarter'):return [(tag,0,j,.002 if series=='half' else .001,series) for tag,j in product(ROOTS,range(4))]
if __name__=='__main__':
    if sys.argv[1]=='prep':build()
    elif sys.argv[1]=='gather':gather(sys.argv[2])
    else:
        series=sys.argv[1]
        with ProcessPoolExecutor(int(sys.argv[2])) as pool:
            for i,(r,t) in enumerate(pool.map(process,jobs(series),chunksize=1)):print(i+1,r[0]['root'],r[0]['b'],r[0]['j'],t,flush=True)
        gather(series)
