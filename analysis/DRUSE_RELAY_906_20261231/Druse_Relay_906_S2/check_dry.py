"""Cross-check the donor-only trajectories against their paired wet trajectories."""
import os,csv
from pathlib import Path
import numpy as np
from validate_raw import inventory,draws,vel,static,ids,RADII
def same(a,b,tol=1.e-10):
    assert abs(float(a)-float(b))<tol,(a,b)
D=Path(os.environ.get("S2OUT",Path(__file__).resolve().parent))
g,inp=inventory()
def rows(n):
    with (D/'results'/(n+'.csv')).open() as f:return list(csv.DictReader(f))
wet={(r['root'],r['setting'],int(r['j']),int(r['t'])):r for r in rows('growth') if r['step']=='4' and r['b']=='4'}
dry=rows('dry')
d={(r['root'],r['setting'],int(r['j']),int(r['t'])):r for r in dry}
assert len(d)==len(dry)==96*11
n=0
for tag,b,j,s in inp:
    if b!=4 or s[0]!='C':continue
    fn=D/'dry'/(s+'4')/f'{tag}_4_{j}.npz'
    with np.load(fn) as w:
        X,v0,v,T=w['x'],w['v0'],w['v'],w['th']
    big=ids(g[tag,3.40]['G1_ids'])
    keep=np.searchsorted(sorted(big),ids(g[tag,RADII[s[1]]]['G1_ids']))
    raw=draws(tag,b,len(big))[1][keep]
    a=np.array([float(inp[tag,4,k,s]['PE']) for k in range(4)])
    vv=vel(X[0],raw,.055+2*(a.mean()-a[j])/(3*len(raw)-3))
    assert np.array_equal(vv,v0)
    assert (T[:225,3]==.215).all() and (T[225:,3]==.055).all()
    same(static(X[0],v0),T[0,4],1e-8)
    same(static(X[-1],v),T[-1,6],1e-8)
    with np.load(D/'state'/(s+'4')/fn.name) as w:
        assert np.array_equal(w['x'][0,:len(raw)],X[0])
    core=np.isin(keep,np.searchsorted(sorted(big),ids(g[tag,2.65]['G1_ids'])))
    ii,jj=np.triu_indices(len(raw),1)
    pairs=np.sum((X[:,ii]-X[:,jj])**2,axis=2)<=1.35**2
    for t,x in enumerate(pairs):
        key=tag,s,j,6*t
        z=d[key]
        same(z['dry_core'],x[pairs[0]&core[ii]&core[jj]].mean())
        same(z['dry_keep'],x[pairs[0]].mean())
        same(z['wet_core'],wet[key]['core_keep'])
        same(z['wet_ret'],wet[key]['retained_D5'])
        same(z['dry_ret'],len(ids(z['dry_ids'])))
    n+=1
assert n==96 and len(list((D/'dry').glob('*/*.npz')))==96
for w in rows('dry_summary'):
    sample=[r for r in dry if r['j'] in w['arms'] and r['setting']==w['setting'] and r['t']=='60']
    assert len(sample)==16
    for part in ('wet','dry'):
        same(w[part+'_core'],sum(float(r[part+'_core']) for r in sample)/16)
        same(w[part+'_ret'],sum(int(r[part+'_ret']) for r in sample))
print('OK 96 donor-only trajectories, 1056 matched frames')
