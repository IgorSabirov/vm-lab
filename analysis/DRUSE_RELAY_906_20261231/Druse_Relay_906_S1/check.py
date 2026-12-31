"""Check the supplement in isolation. Use python3 check.py with NumPy."""
import hashlib,csv,collections,itertools,os
from pathlib import Path
import numpy as np
os.chdir(Path(__file__).resolve().parent)
def sha(x):return hashlib.sha256(x).hexdigest()
def rows(p):
    with open(Path('results')/(p+'.csv')) as f:return list(csv.DictReader(f))
def key(r):return (r['root'],r['b'],r['j'])
def by(t):
    d=collections.defaultdict(list)
    for r in t:d[key(r)].append(r)
    return d
if not __debug__:raise SystemExit('assertions disabled')
if Path('SHA256SUMS').exists():
    for ln in Path('SHA256SUMS').read_text().splitlines():
        h,p=ln.split('  ',1)
        assert sha(Path(p).read_bytes())==h,p
d=rows('branches');m=by(d);u=by(rows('input_S1'))
assert len(d)==256 and len(m)==128 and set(m)==set(u)
for k,t in m.items():
    assert sorted(r['h']for r in t)==['2','4']
    assert all(r['matched']==str(int(r['j'] in ('0','3')))for r in t)
rset=by(rows('S1'));assert len(rset)==96
for k,v in rset.items():
    f=Path('state/S1')/('_'.join(k)+'.npz')
    assert k[1]!='0' and len(v)==7
    data=u[k][0];n=int(data['seed'])
    with np.load(f) as w:
        x=w['x'];y=w['F']
        assert x.shape==(11,n+1450,3) and y.shape==(6,1450,3)
        assert sha(x[0].tobytes())==data['x']
        assert sha(w['th'][0].tobytes())==data['h2']
        assert np.array_equal(y[0],x[-1,n:])
        assert np.isfinite(y).all() and (w['post'][:,1]==1.).all()
        for r,a in zip(v,[x[-1],*y]):
            assert sha(a.tobytes())==r['hash']
            assert len(set(r['pids'].split()))==int(r['Y'])
    t=next(r for r in m[k]if r['h']=='2')
    assert v[-1]['Y']==t['Y'] and t['event']==str(int(int(t['Y'])>=3))
    stable=set.intersection(*(set(r['pids'].split())for r in v))
    assert stable==set(t['same_ids'].split())
for series in ['large','largeH','S1']:
    F=by(rows('fixed_'+series))
    for k,T in F.items():
        p=next(r for r in m[k]if r['h']==('4' if series=='large' else '2'))
        assert {r['center']for r in T}==set(p['cb_ids'].split())
        joint=set()
        for r in T:
            sites=set([r['center']]+r['sites'].split())
            assert len(sites)==19 and all(0<=int(i)<1450 for i in sites)
            assert (r['sequence']=='1111111')==(r['fixed']=='1')
            if r['fixed']=='1':
                assert float(r['maxerr'])<=.27 and int(r['nearest'])==1
                if int(r['alsoY']):joint.add(r['center'])
        assert joint==set(p['joint_ids'].split())
    early=rows('early_'+series)
    assert len(early)==11*sum(int(r['fixed'])*int(r['alsoY']) for t in F.values() for r in t)
    assert all(int(r['registered']) for r in early if r['t']=='60')
for t in rows('totals'):
    r=[x for x in d if x['h']==t['h'] and (t['subset']=='all' or (x['b']=='0')==(t['subset']=='prior'))]
    for sel,z in [('matched','1'),('one','0')]:
        a=[int(x[t['metric']]) for x in r if x['matched']==z]
        assert sum(a)==int(t[sel]) and len(a)==int(t['narm'])
print('Verified 96 new trajectories, 128 matched inputs, 256 branches, IDs, tabulations and file hashes.')
raw=[]
for series in ['large','largeH','S1']:
    v=by(rows('paired_'+series))
    for k,triplet in v.items():
        a,b,c=triplet
        assert (a['sign'],b['sign'],c['sign'])==('cut','plus','minus')
        original=next(r for r in m[k] if r['h']==('4' if series=='large' else '2'))
        assert b['Y']==original['Y'] and b['cb']==original['plane']
        with np.load(Path('state/paired')/(series+'_'+'_'.join(k)+'.npz')) as w:
            assert w['F'].shape==(6,1450,3) and np.isfinite(w['F']).all()
            assert (w['post'][:,1]==1.).all()
            if series=='S1':
                with np.load(Path('state/S1')/('_'.join(k)+'.npz')) as parent:
                    assert np.array_equal(w['F'][0],parent['F'][0])
        for r in triplet:
            assert int(r['cb'])==len(set(r['cbids'].split()))
            assert int(r['newCB'])==len(set(r['cbids'].split())-set(a['cbids'].split()))
            assert int(r['disjoint'])==len(set(r['disjoint_ids'].split()))
            if r['echo_x']:assert max(float(r['echo_x']),float(r['echo_v']))<1.e-6
        raw.append(c)
assert len(raw)==256
p=rows('responses')
assert len(p)==768
for r in rows('responses_summary'):
    x=[z for z in p if r['h']==z['h'] and r['sign']==z['sign'] and (r['subset']=='all' or z['b']!='0')]
    for arm,choice in [('matched','03'),('one','12')]:
        assert sum(int(z[r['metric']]) for z in x if z['j'] in choice)==int(r[arm])
print('Verified 256 opposite-velocity endpoints, input IDs, and paired responses.')
a=rows('release')
assert len(a)==180
for r in rows('release_check'):
    z=[u for u in a if u['series']==r['series'] and u['case']==r['case'] and u['sg']==r['sign'] and u['frame']=='5']
    assert len(z)==3 and ' '.join(u['cb'] for u in z)==r['cb']
    assert ' '.join(u['Y'] for u in z)==r['Y'] and r['same_Yids']=='1'
for k,n,old in [('2p_3_3',8,5),('2m_3_3',4,0),('0p_0_3',5,1)]:
    t=[r for r in rows('decomposition')if r['case']==k and int(r['plus'])]
    assert len(t)==n and sum(int(r['plus_same_support']) for r in t)==old
print('Verified 30 selected release continuations and support decomposition.')
