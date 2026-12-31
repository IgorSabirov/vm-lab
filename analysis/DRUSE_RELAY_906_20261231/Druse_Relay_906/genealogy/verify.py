"""Read-only checks against saved arrays. No shared library required."""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'): os.environ[name]='1'
os.environ.setdefault('LINEAGE_TMP','.')
from finite import *
from functools import lru_cache
from scipy.spatial.distance import cdist
import finite
import itertools
def rows(name):
    with open(O/f'{name}.csv') as f:return list(csv.DictReader(f))
def near(x,y):assert abs(float(x)-float(y))<1.e-11*max(1.,abs(float(y))), (x,y)
def center(x):
    jj,_=shell(x,G[3:])
    def value(u):
        w=((u[:,None]+u[None])**2).sum(-1)
        @lru_cache(None)
        def f(t):
            if not t:return 0.
            return min(w[t[0],t[j]]+f(t[1:j]+t[j+1:]) for j in range(1,len(t)))
        return f(tuple(range(12)))*12/(u*u).sum()
    return np.mean([value(x[t]-x[i]) for i,t in zip(G[3:],jj)])
finite.terminal=lambda x:(center(x),)
def test(h):
    q=dict(np.load(I/'start.npz'));x=np.load(I/f'H{h}.npz')['x']
    u=np.load(O/f'observed{h}.npz');T=np.load(O/f'adjoint{h}.npz')
    assert u['hops'].shape==(6001,9) and (u['hops'][:,:3]==3).all()
    assert np.all(u['distances'][:,:3]>2.3)
    assert not np.intersect1d(T['source'],T['target']).size
    assert norm(T['gradient'][2][T['source']-512])==0
    assert norm(T['gradient'][1][T['source']-512])>0
    cls=data[f'packing{h}']
    assert (u['C'][cls==1]<.5).all() and (u['C'][cls==2]>.5).all()
    near(center(x[13]),np.mean(u['C'][7800,3:]))
    assert float(next(r for r in rows('bounds') if int(r['h'])==h)['bound'])>2.3
    for mode in ('active','frozen'):
        ctrl=[float(r[mode]) for r in rows('controls') if int(r['h'])==h]
        assert len(ctrl)==50
        m=next(r for r in rows('matched') if int(r['h'])==h and r['mode']==mode)
        near(np.median(ctrl),m['median'])
        assert sum(z>float(m['ref']) for z in ctrl)==int(m['above'])
    r=[a for a in rows('finite') if int(a['h'])==h]
    assert len(r)==14 and max(float(a['error']) for a in r)<.001
    paths=np.loadtxt(I/f'paths{h}.csv.gz',delimiter=',',skiprows=1)
    for q1 in rows('relay'):
        if int(q1['h'])!=h:continue
        fields=['h','first','step','k'];count=int(q1['changes'])
        route=[r for r in rows('routes') if all(r[k]==q1[k] for k in fields)]
        assert count==int(q1['reverse']) and len(route)==max(0,count)
        if count<=0:continue
        chain=[int(r['old']) for r in route]+[int(route[-1]['new'])]
        assert chain[1:]==[int(r['new']) for r in route]
        ts=[int(r['frame']) for r in route]
        assert min(ts)>=int(q1['first']) and max(ts)<=6247 and np.all(np.diff(ts)>0)
        def ids(j,i):
            t=round(.002*i,3)
            tab=paths[paths[:,0]==j]
            v=tab[(tab[:,2]<=t)&((tab[:,3]>t)|((i==6247)&(tab[:,3]==t)))]
            assert len(v)==1
            return set(v[0,4:].astype(int))
        assert ids(chain[0],int(q1['first']))&set(G[:3]+512)
        assert ids(chain[-1],6247)&set(G[3:]+512)
        for a,b,t in zip(chain,chain[1:],ts):
            assert len(ids(a,t)&ids(b,t))>=int(q1['k'])
    for query in rows('sweep'):
        if int(query['h'])!=h:continue
        route=[r for r in rows('sweep_witness') if all(r[k]==query[k] for k in ('h','first','k','delay'))]
        assert len(route)==max(0,int(query['changes']))
        if not route: continue
        prev=None;last=-1e9
        for row in route:
            old,new=int(row['old']),int(row['new'])
            if prev is not None:assert old==prev
            when=float(row['infimum']);until=float(row['contact_until'])
            assert when>=last+float(query['delay'])-1e-10 and when<until
            def atoms(j):
                line=paths[paths[:,0]==j]
                use=line[(line[:,2]<=when)&(line[:,3]>=until)]
                assert len(use)==1
                return set(use[0,4:].astype(int))
            assert len(atoms(old)&atoms(new))>=int(query['k'])
            last=when;prev=new
    if h==8:
        assert [int(r['count']) for r in rows('aperture')]==[7,8,7,8]
        assert sum(int(r['changes'])==7 for r in rows('phase'))==8
    print('Verified geometry, gradients, relay',h,flush=True)
    actions=rows(f'finite_actions{h}')
    events=rows(f'finite_events{h}')
    assert len(actions)==6 and len(events)==108
    for act in actions:
        if act['patch']=='archive':continue
        assert float(act['max_drift'])<.175 and all(float(act[val])<1e-12 for val in ['P','L','K'])
        path=O/f"branch{h}_{act['patch']}{act['sign']}.npz"
        d=np.load(path)
        near(norm(d['dv']),float(act['delta']))
        assert set(np.flatnonzero(norm(d['dv'],axis=1)>0)+512)==set(d['ids'])
        for i,y in zip(d['saved'],d['x']):
            e=next(r for r in events if r['patch']==act['patch'] and r['sign']==act['sign'] and int(r['i'])==i)
            result=counts(y,q)
            for key in ['label','ids','n0','n2','marked']:assert str(result[key])==e[key]
            near(result['C'],e['C'])
            witness=[r for r in rows('event_tests') if int(r['h'])==h and r['trial']==act['patch']+act['sign'] and int(r['i'])==i]
            assert len(witness)==3
            assert sum(r['first_failure']=='registered' for r in witness)==result['marked']
    print('Verified finite interventions',h)
def layercheck():
    q=dict(np.load(I/'start.npz'));old=support(data['neighbors9'][1800]-512)[0]
    witness=[r for r in rows('layer') if r['axis']=='N0' and r['eps']=='5' and r['tol']=='12']
    src=next(r for r in witness if r['case']=='source-1')
    ids=np.array([int(x)-512 for x in src['ids'].split()])
    assert len(ids)==14
    for r in rows('cohort'):
        tag=r['case']
        x=np.load(I/'H9.npz')['x'][3] if tag=='initial_B' else np.load(O/f'branch9_{tag}.npz')['x'][-1]
        k=look(x)[0][ids]
        assert r['labels']==''.join('UFH'[i] for i in k)
        nbr=np.unique(np.argsort(cdist(x[ids],x),axis=1)[:,:13])
        assert len(nbr)==int(r['n_with_neighbors']) and not np.intersect1d(old,nbr).size
        if tag=='source-1':
            near(cdist(x[ids],x[old]).min(),src['nearest_old'])
            graph=cdist(x[ids],x[ids])<=1.35
            assert np.linalg.matrix_power(graph.astype(int),13).min()>0
    print('Verified layer composition and disjointness')
if __name__=='__main__':
    for h in (8,9):test(h)
    layercheck()
