"""Cross-check observer tables without importing run.py, observe.py, stats.py or parent code."""
import os, csv
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree

D=Path(os.environ.get("S2OUT",Path(__file__).resolve().parent))
def rows(name):
    with (D/'results'/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def bucket(x,k):
    g=defaultdict(list)
    for r in x:g[k(r)].append(r)
    return g
def key(r):return r['step'],r['setting'],r['root'],r['b'],r['j']
def close(a,b,eps=1e-8):
    assert abs(float(a)-float(b))<eps,(a,b)
def ids(x):return set(map(int,x.split()))
def fit(moving,fixed):
    # Orthogonal Procrustes with centering and determinant correction
    a=moving.mean(0);b=fixed.mean(0)
    u,_,v=np.linalg.svd((fixed-b).T@(moving-a))
    w=(u@np.diag([1.,1.,np.sign(np.linalg.det(u@v))])@v).T
    return w,b-a@w
def component(x):
    # Only the largest connected component of the new matter at t=60.
    from scipy.sparse.csgraph import connected_components
    t=cKDTree(x)
    _,l=connected_components(t.sparse_distance_matrix(t,1.48,output_type='coo_matrix'),directed=False)
    return np.flatnonzero(l==np.bincount(l).argmax())
def phase(y,n):
    # Direct atan2, edges ordered by increasing height.
    e=np.eye(3)[np.argmin(abs(n))]
    e=e-n*np.dot(e,n);e/=np.linalg.norm(e)
    f=np.cross(n,e)
    i,j=cKDTree(y).query_pairs(1.35,output_type='ndarray').T
    h=y@n
    delta=(y[j]-y[i])*np.sign(h[j]-h[i])[:,None]
    u,v=delta@e,delta@f
    keep=(abs(h[i]-h[j])>.55)&(np.hypot(u,v)>.3)
    angle=3*np.arctan2(v,u)
    def half(s):
        idx=keep&(s*h[i]>.45)&(s*h[j]>.45)
        if not idx.any():return 0j
        return complex(np.mean(np.cos(angle[idx])),np.mean(np.sin(angle[idx])))
    return np.array([half(1),half(-1)])
def main():
    if not __debug__:raise RuntimeError('No -O')
    cases=rows('cases')
    assert len(cases)==len({key(r) for r in cases})==640
    geo={(r['root'],float(r['R'])):r for r in rows('geometry')}
    growth=bucket(rows('growth'),key);orient=bucket(rows('orientation'),key)
    sites=bucket(rows('sites'),lambda r:(key(r),float(r['t'])))
    signerr=[];dense=[];nhit=0
    for w in cases:
        k=key(w);h,s,root,b,j=k
        m=int(w['m']);j=int(j)
        g=geo[root,float(w['R'])];n=np.array([float(g['n'+a]) for a in 'xyz'])
        core=np.isin(list(map(int,g['G1_ids'].split())),list(ids(geo[root,2.65]['G1_ids'])))
        path=D/'state'/(s+h)/(root+'_'+b+'_'+str(j))
        with path.with_suffix('.csv').open() as f:raw=list(csv.DictReader(f))
        for name,obs in [('Ypre',raw[0]),('Ycut',raw[1]),('Y',raw[-1])]:
            assert int(w[name])==int(obs['Y'])
        assert ids(w['Yids'])==ids(raw[-1]['pids'])
        assert ids(w['stable_ids'])==set.intersection(*[ids(v['pids']) for v in raw])
        assert int(w['stableY'])==len(ids(w['stable_ids']))
        assert int(w['event'])==int(int(w['Y'])>=3)
        assert int(w['five'])==int(int(w['plane'])>=3)
        assert int(w['same'])+int(w['opposite'])<=int(w['plane'])
        with np.load(path.with_suffix('.npz')) as file:
            X,F=file['x'],file['F']
        G=growth[k];O=orient[k]; assert len(G)==11 and len(O)==46
        x=X[0,:m]
        i,l=np.triu_indices(m,1)
        mark=np.sum((x[i]-x[l])**2,axis=1)<=1.35**2
        a=i[mark];b0=l[mark];inner=core[a]&core[b0]
        d2=np.sum((X[:,a]-X[:,b0])**2,axis=2)
        retained=d2<=1.35**2
        for t,v in enumerate(G):
            assert int(v['t'])==6*t
            close(v['keep'],retained[t].mean());close(v['core_keep'],retained[t,inner].mean())
            close(v['area'],(float(v['area_d'])+float(v['area_g']))/2)
        close(w['core_keep'],G[-1]['core_keep'])
        close(w['keep'],G[-1]['keep'])
        close(w['area'],G[-1]['area'])
        areas=[float(v['area']) for v in G]
        close(w['area_mean'],(sum(areas[1:-1])+.5*(areas[0]+areas[-1]))/10)
        dense.append(abs(float(w['area'])-float(w['area1024'])))
        y=X[-1,:m];z=F[0]
        assert int(w['pairs'])==cKDTree(y).count_neighbors(cKDTree(z),1.35)
        # Reconstruct the unrotated reference by undoing the indicated half turn.
        ht=x@n
        chosen=((ht>.45)&bool(j&1))|((ht<-.45)&bool(j&2))
        ref=x.copy()
        ref[chosen]=2*ht[chosen,None]*n-x[chosen]
        psi=phase(ref,n)
        axis=np.array([(-1)**(j&1),(-1)**(j>>1)])
        R,d=fit(y,x);c=component(z)
        Q,q=fit(F[-1,c],z[c])
        pos=(F[-1]@Q+q)@R+d
        near=cKDTree(y).query(z)[0]<2.30
        for part,tgt in [('free',pos),('lab',F[-1]),('near',pos[near]),('far',pos[~near])]:
            A=(phase(tgt,n)*psi.conjugate()).real/abs(psi)
            signerr.append(abs(float(w[part+'_own'])-np.mean(axis*A)))
            close(w[part+'_other'],np.mean(axis[::-1]*A))
            close(w[part+'_accuracy'],.5+.5*np.sign(axis*A).mean())
        sets=[]
        for t,v,idstr in [(60,'startplane','startids'),(66,'plane','Cids')]:
            obs=sites[k,t];assert len(obs)==int(w[v]) and ids(w[idstr])=={int(r['center']) for r in obs}
            groups={}
            for r in obs:
                ii=list(map(int,r['sites'].split()));a0=int(r['center'])
                assert ii[0]==a0 and len(set(ii))==len(ii)==19 and min(ii)>=0 and max(ii)<1450
                assert int(r['near_sites'])==int(near[ii].sum())
                coords=z@R+d if t==60 else pos
                assert abs(coords[a0]@n)<=.55+1e-8
                groups[a0]=set(ii);nhit+=1
            sets.append(groups)
        before,after=sets
        assert int(w['fixed19'])==sum(before.get(i)==v for i,v in after.items())
    assert max(signerr)<1.e-8
    for t in rows('summary'):
        q=[r for r in cases if r['step']==t['step'] and r['setting']==t['setting'] and (t['arms']=='all' or r['j'] in t['arms'])]
        assert len(q)==int(t['n'])
        for col in ('event','Y','connected','five','core_event','lab_event','perp_event','stableY_event','same','opposite'):
            assert int(t[col])==sum(int(r[col]) for r in q)
        for col in ('keep','area','area_mean','core_keep','free_own','free_other','free_accuracy','lab_own'):
            close(t[col],np.mean([float(r[col]) for r in q]))
    for t in rows('paired'):
        if t['metric']!='d_event':continue
        def rate(which):
            if which=='zero':return 0.
            q=[r for r in cases if r['setting']+r['step']==which and (t['kind']!='step' or r['b']=='4')]
            return sum(int(r['event'])*(1 if r['j'] in '03' else -1) for r in q)*2/len(q)
        close(t['mean'],rate(t['new'])-rate(t['old']))
    print('OK 640 cases, 7040 growth frames, 29440 orientation records,',nhit,'CBABC instances')
    print('max own projection error',max(signerr),'area |256-1024| mean max',np.mean(dense),max(dense))
if __name__=='__main__':main()
