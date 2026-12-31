"""Paired donor-only branch, b=4 at dt=0.004."""
from run import *
from observe import preserved
import csv

def conditions():
    return [t for t in jobs() if t[1]==4 and t[3]==4 and t[4][0]=='C']
def drypath(t):return OUT/'dry'/(label(t)+'.npz')
def series(t):
    root,b,j,h,s=t
    q,v,m,n=initial(root,b,j,s)
    with np.load(file(t)) as f:wet=f['x'][:,:m];wth=f['th']
    assert np.array_equal(wet[0],q[:m])
    if '--measure' not in sys.argv:
        X,V,th=ex.run(q[:m],v[:m],dt=.004,save=25)
        drypath(t).parent.mkdir(exist_ok=True,parents=True)
        np.savez(drypath(t),x=X,v0=v[:m],v=V[-1],th=th)
    with np.load(drypath(t)) as f:
        X=f['x'];th=f['th']
        assert np.array_equal(f['v0'],v[:m])
        assert abs(ex.energy(X[-1])+.5*(f['v']**2).sum()-th[-1,6])<1e-8
    assert np.array_equal(wet[0],X[0])
    assert np.array_equal(th[:,3],wth[:,3])
    assert np.isfinite(X).all() and np.isfinite(th).all()
    assert abs(ex.energy(X[0])+.5*(v[:m]**2).sum()-th[0,4])<1e-8
    sel=quartet(root,b,s)[7]
    pairs=cKDTree(X[0]).query_pairs(1.35,output_type='ndarray')
    core=pairs[sel[pairs].all(1)]
    seed=ex.look(X[0])[5]
    r=[]
    for i,(z,w) in enumerate(zip(X,wet)):
        row=dict(root=root,b=b,j=j,setting=s,t=6*i,m=m,D5init=len(seed))
        for kind,p in [('dry',z),('wet',w)]:
            k=ex.look(p)[5]
            ids=np.intersect1d(seed,k)
            row.update({kind+'_keep':preserved(p,pairs)/len(pairs),kind+'_core':preserved(p,core)/len(core),
                    kind+'_rms':ex.fit(X[0],p)[2],kind+'_D5':len(k),kind+'_ret':len(ids),kind+'_ids':ex.ids(ids)})
        r.append(row)
    return r
if __name__=='__main__':
    data=[]
    with ProcessPoolExecutor(int(os.environ.get('WORKERS','2'))) as p:
        for i,v in enumerate(p.map(series,conditions()),1):
            data+=v
            if i%16==0:print('paired dry',i,flush=True)
    ex.savecsv(OUT/'results'/'dry.csv',data)
    agg=[]
    for s,k in product(['CS','CM','CL'],[0,1]):
        a=[r for r in data if r['setting']==s and r['t']==60 and int(r['j'] in [0,3])==k]
        z=dict(setting=s,arms='03' if k else '12',n=len(a),init=sum(r['D5init'] for r in a))
        for f in ['keep','core','rms','D5','ret']:
            x=np.array([r['dry_'+f] for r in a])
            y=np.array([r['wet_'+f] for r in a])
            g=np.sum if f in ('D5','ret') else np.mean
            z.update({'dry_'+f:g(x),'wet_'+f:g(y),'win_'+f:int(sum(x>y)),'tie_'+f:int(sum(x==y))})
        print(s,z['arms'],z['dry_core'],z['wet_core'],z['init'],z['dry_ret'],z['wet_ret'],flush=True)
        agg.append(z)
    ex.savecsv(OUT/'results'/'dry_summary.csv',agg)
