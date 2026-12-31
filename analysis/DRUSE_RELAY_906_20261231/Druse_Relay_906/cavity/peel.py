from two import *
from grains import _local
def classify(y):
    i=np.linalg.norm(y-y.mean(0),axis=1).argmin()
    k=_local(y,cKDTree(y),.15,1.35)[0][i]
    v=np.delete(y,i,axis=0)-y[i];r=np.linalg.norm(v,axis=1)
    z=v/r[:,None]
    near=(z@z.T<=np.cos(165*np.pi/180))
    p=int(near.sum()//2)
    s=(2 if p==3 else 1 if p==6 else 0) if near.sum(1).max()<=1 else 0
    return dict(mid=i,cls=k,pairs=p,alt=s,rmax=max(r),rmin=min(r))
def test(tag,b,j):
    X,n=init(tag);a=X[j]
    q,_=prep(a,supply(tag,b,1),False)
    y=np.vstack([a,q])
    v=random_v(y,[351906,ROOTS.index(tag),b])
    rr=[]
    for dt in (.004,.002,.001):
        f,u,_=run(y,v,dt=dt,blocks=10,save=10,alpha=0.)
        R,h=fit(a,f[-1,:66])
        d=obs(f[-1]@R+h,n)
        Y,W,T=run(f[-1,66:],u[-1,66:],dt=dt,blocks=10,save=1,alpha=0.)
        for k,z in enumerate(Y):
            rr.append(dict(tag=tag,b=b,j=j,dt=dt,beforeD=d['hitD'],beforeF=d['hitF'],frame=k,
                drift=max(abs(T[:,5]-T[0,4]))/len(z),**classify(z)))
    return rr
if __name__=='__main__':
    rr=[]
    for tag in ROOTS:
        for b in range(4):
            for j in range(4):
                rr.extend(test(tag,b,j))
        write('peel',rr);print(tag,len(rr),flush=True)
