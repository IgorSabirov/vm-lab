from pair import *
from itertools import product
cases=[('large','2m_3_3'),('large','3m_2_3'),('largeH','0p_0_3'),('S1','0m_3_3'),('S1','2p_3_3')]
def one(args):
    s,k,dt,sg=args;t,b,j=k.split('_')
    B,n,m=ref(t)
    with np.load(Path('state',s,k+'.npz'))as w:
        z=w['F'][0];v=w['v'][m:];R,d,_=fit(w['x'][0,:m],w['x'][-1,:m])
    F,V,th=run(z,v*sg,dt=dt,blocks=25,warm=0,alpha=0.,save=5)
    use=largest(z);rr=[]
    for i,f in enumerate(F):
        H,h,_=reg(z,f,use)
        r,_=classify(f,H@R,h@R+d,n,B)
        rr.append(dict(series=s,case=k,dt=dt,sg=sg,frame=i,hash=__import__('hashlib').sha256(f.tobytes()).hexdigest(),**r))
    return rr
def score(s,k):
    t,b,j=k.split('_')
    B,n,m=ref(t)
    with np.load(Path('state',s,k+'.npz'))as w:
        z=w['F'][0];R,d,_=fit(w['x'][0,:m],w['x'][-1,:m])
    a=z@R+d;L=candidates(a);q,A=choose(L,m=3)
    tree=cKDTree(a)
    _,ix=tree.query(a[q,None]+template@A)
    allsites=set(q)|set(ix.flatten())
    rows=[]
    for eps in [.27,.31]:
        u,D=choose(L,m=3,r=eps)
        cond=(abs(D[:,2]@n)>=np.cos(np.deg2rad(12)))&(abs(a[u]@n)<=.55)
        rows.append(dict(series=s,case=k,eps=eps,anywhere=len(u),inplane=sum(cond),which=ids(u[cond])))
    data=[]
    for r in read('results/fixed_'+s+'.csv'):
        if '_'.join(r[x]for x in ('root','b','j'))!=k:continue
        i=int(r['center']);q=np.array(list(map(int,r['sites'].split())))
        T=polar((template.T@(a[q]-a[i]))[None])[0]
        err=np.linalg.norm(a[q]-a[i]-template@T,axis=1)
        data.append(dict(series=s,case=k,id=i,error=max(err),near=sum(tree.query(a[i]+template@T)[1]==q),occupied=sum(err<=.27),h=abs(a[i]@n),theta=np.degrees(np.arccos(np.clip(abs(T[2]@n),0,1))),overlap=len(({i}|set(q))&allsites)))
    return rows,data
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:
        jobs=[(*case,dt,sg)for case,dt,sg in product(cases,[.004,.002,.001],[1,-1])]
        a=[r for t in pool.map(one,jobs)for r in t]
        savecsv('results/release.csv',a)
        b,c=zip(*(score(*w) for w in cases))
        savecsv('results/position.csv',sum(b,[]));savecsv('results/oldsites.csv',sum(c,[]))
