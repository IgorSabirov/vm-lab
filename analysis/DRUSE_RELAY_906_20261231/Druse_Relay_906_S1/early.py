from fixed import *
from collections import defaultdict
def trace(s):
    G=defaultdict(list)
    for r in read('results/fixed_'+s+'.csv'):
        if r['fixed']==r['alsoY']=='1':
            G[r['root'],r['b'],r['j']].append(r)
    out=[]
    for (t,b,j),v in G.items():
        B,n,m=ref(t)
        center=np.array([int(r['center']) for r in v])
        cols=np.array([list(map(int,r['sites'].split()))for r in v])
        expected=np.array([int(r['sign']) for r in v])
        W=np.broadcast_to(B,(len(center),3,3))
        with np.load(Path('state',s,f'{t}_{b}_{j}.npz')) as w: X=w['x']
        for i,g in enumerate(X):
            R,d,_=fit(X[0,:m],g[:m]);q=g@R+d
            x=q[center+m]
            T=polar(template.T@(q[cols+m]-x[:,None]))
            pred=x[:,None]+template@T
            err=np.linalg.norm(pred-q[cols+m],axis=2).max(axis=1)
            ok=(cKDTree(q).query(pred)[1]==cols+m).all(axis=1)&(err<=.27)
            ori=align(W,T,1).astype(int)-align(W,T,-1).astype(int)
            hit=(ori==expected)&(abs(x@n)<=.55)&(abs(T[:,2]@n)>=np.cos(np.deg2rad(12)))&ok
            if i==10:assert hit.all()
            dis=cKDTree(q[:m]).query(q[np.column_stack([center,cols])+m])[0]
            for k,h in enumerate(center):
                out.append(dict(series=s,root=t,b=b,j=j,center=h,t=6*i,local=int(ok[k]),registered=int(hit[k]),maxerr=err[k],center_min=dis[k,0],group_min=min(dis[k]),contacts=int(np.sum(dis[k]<2.30))))
    savecsv('results/early_'+s+'.csv',out)
    print(s,len(out)//11)
if __name__=='__main__':
    for s in sys.argv[1:]:trace(s)
