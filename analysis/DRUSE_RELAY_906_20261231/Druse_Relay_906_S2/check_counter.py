"""Audit the post-selection quartet independently from the observer code."""
import os,csv
from pathlib import Path
from collections import defaultdict
import numpy as np
from validate_raw import links,sha,static
D=Path(os.environ.get("S2OUT",Path(__file__).resolve().parent))
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
cs=read(D/'results/counter.csv');times=read(D/'results/counter_time.csv')
groups=defaultdict(dict)
assert len(cs)==8 and len(times)==136
for r in read(D/'results/counter_sites.csv'):
    v=list(map(int,r['sites'].split()))
    assert v[0]==int(r['center']) and len(set(v))==19 and min(v)>=-176 and max(v)<1450
    assert sum(i<0 for i in v)==int(r['mater_donor'])
    if min(v)>=0:groups[r['step'],r['j'],r['stage'],r['time']][v[0]]=set(v)
base={a['j']:a for a in read(D/'results/cases.csv') if a['root']=='3m' and a['b']=='5' and a['step']=='4' and a['setting']=='CL'}
for j in '0123':
    x0=None
    for h in '42':
        p=(D if h=='4' else D/'counter')/'state'/('CL'+h)/('3m_5_'+j)
        raw=read(p.with_suffix('.csv'))
        with np.load(p.with_suffix('.npz')) as w:
            x=w['x'];F=w['F'];th=w['th']
            assert np.array_equal(x[-1,176:],F[0])
            assert abs(static(F[-1],w['U'])-w['post'][-1,6])<1e-8
        if x0 is not None:assert np.array_equal(x0,x[0])
        x0=x[0]
        a,=[r for r in cs if r['step']==h and r['j']==j]
        if h=='4':
            assert all(a[k]==base[j][k] for k in ['Y','plane','lab_event','links','stableY','Cids','Yids'])
        q=[r for r in times if r['step']==h and r['j']==j]
        assert len(q)==17
        seq=[]
        for t in q:
            g=groups[h,j,t['stage'],t['time']]
            assert set(g)==set(map(int,t['C19ids'].split()))
            assert len(g)==int(t['C19'])
            seq.append(g)
        common=set.intersection(*[set(map(int,r['pids'].split())) for r in raw])
        stable={i for i in seq[-7] if all(u.get(i)==seq[-7][i] for u in seq[-6:])}
        assert stable==set(map(int,a['stable19'].split()))
        assert common&stable==set(map(int,a['joint'].split()))
        for k,r in enumerate(raw):
            v=x[-1] if k==0 else F[k-1]
            assert sha(v)==r['hash'] and r['Y']==q[k-7]['Ynew']
            ii=list(map(int,r['pids'].split()))
            assert links(v[-1450:][ii])==int(r['links'])
        assert raw[-1]['Y']==a['Y']
print('OK 4 supplementary trajectories compared with 4 main paths, 136 records')
