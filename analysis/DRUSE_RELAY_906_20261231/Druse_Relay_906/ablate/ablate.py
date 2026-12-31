import numpy as np,sys,csv,hashlib
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from concurrent.futures import ProcessPoolExecutor
sys.path[:0]=['../renewal','../contact']
from layers import candidates,choose,polar,align,template,d,cKDTree,save
from LJfast.md import run
def initial():
    w=np.load('input.npz');xi=w['gx'];vi=w['gv'];m=len(w['ix'])
    ids=w['birth']*10000+w['serial'];assert ids.min()//10000==5 and m==794
    raw=np.load('../renewal/states.npz');O=np.load('../renewal/orders.npz')
    P='half_2p_13'
    assert np.array_equal(ids[:m],raw[P+'id'])
    xx=raw[P+'x']
    assert np.max(abs(xx-xx.mean(0)-xi[:m]))<1e-8
    rows=[r for r in csv.DictReader(open('../renewal/intact_sites.csv')) if r['s']=='half' and r['tag']=='2p' and r['j']=='13']
    C=np.array([int(r['center']) for r in rows])
    shell=np.unique(np.r_[C,*[list(map(int,r['sites'].split())) for r in rows]])
    I=np.where(np.isin(ids,shell))[0]
    assert len(I)==112 and len(C)==13
    full=O[P+'fulli'];R=O[P+'fullR']
    select=np.isin(ids[full],C);u=R[np.where(ids[full]==50291)[0].item(),2]
    masks={'whole':np.array([],int),'target':I}
    for name,sg in [('plus',1),('minus',-1)]:
        masks[name]=linear_sum_assignment(cdist(xi[I]+sg*3*d*u,xi[:m])**2)[1]
    common=np.setdiff1d(np.arange(m),np.concatenate(list(masks.values())))
    return xi,vi,ids,masks,common,xi[full[select]],R[select],C
def score(X,remain,frame,centers,R,C):
    x0,x1=frame;U=polar(((x0-x0.mean(0)).T@(x1-x1.mean(0)))[None])[0]
    o=x1.mean(0)-x0.mean(0)@U
    rms=np.linalg.norm(x0@U+o-x1)/np.sqrt(len(x0))
    Y=centers@U+o;B=R@U
    q,T=choose(candidates(X),m=3)
    d0=np.zeros(len(q),bool);d1=d0.copy()
    for a,b in zip(Y,B):
        mask=abs((X[q]-a)@b[2])<=.55
        d0|=align(np.broadcast_to(b,T.shape),T,1)&mask
        d1|=align(np.broadcast_to(b,T.shape),T,-1)&mask
    near=cKDTree(X).query(X[q,None]+template@T)[1]
    young=remain[q]>=80000;only=young&(remain[near]>=80000).all(1)
    other=~np.isin(remain[q],C)
    return dict(rms=rms,full=len(q),like=d0.sum(),opposed=d1.sum(),other=sum(d0&other),young=sum(d0&young),all19=sum(d0&only),all19_global=sum(only),hits=' '.join(map(str,sorted(remain[q[d0]]))))
def job(args):
    dt,sg,key=args
    xi,vi,ids,masks,common,centers,R,C=initial()
    mask=masks[key];keep=np.setdiff1d(np.arange(len(xi)),mask);ix=np.searchsorted(keep,common)
    x=xi[keep];v=sg*vi[keep]
    X,V,th=run(x,v,dt=dt,blocks=275,warm=250,temp=.222,save=25)
    fname=f'out/{key}_{sg}_{dt}.npz'
    np.savez_compressed(fname,x=X[[0,-1]],v=V[-1],th=th,ids=ids[keep])
    rr=[]
    for i in [0,5,10,11]:
        y=X[i]
        rr.append(dict(dt=dt,sg=sg,mode=key,t=i*6,removed=len(mask),removed_centers=sum(np.isin(ids[mask],C)),overlap=len(set(mask)&set(masks['target'])),anchors=len(common),E=th[0,4],dE=max(abs(th[:,5]-th[:,4]))/len(x),**score(y,ids[keep],(xi[common],y[ix]),centers,R,C)))
    save(fname[:-3]+'csv',rr)
    return rr
if __name__=='__main__':
    tasks=[(dt,sg,key)for dt in (.004,.002) for sg in (1,-1) for key in ('whole','target','plus','minus')]
    results=[]
    with ProcessPoolExecutor(2) as proc:
        for x in proc.map(job,tasks):
            results+=x;print(len(results),x[-1]['mode'],x[-1]['dt'],flush=True)
            save('out/ablate.csv',results)
