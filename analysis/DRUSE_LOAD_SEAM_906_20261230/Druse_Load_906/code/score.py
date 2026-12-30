"""Standalone results from endpoint arrays. Only Python, NumPy and SciPy."""
import csv,json,sys
from pathlib import Path
import numpy as np
from scipy.spatial.distance import pdist,squareform
from scipy.spatial import cKDTree
from grains import analyze
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'tables';OUT.mkdir(exist_ok=True)
axis=np.array([1.,.2,.1]);axis/=np.linalg.norm(axis)
def write(key,rows):
    with (OUT/(key+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def getcomps(q,rc):
    adj=squareform(q<=rc)
    left=np.ones(len(adj),bool)
    cc=[]
    while left.any():
        ids=np.zeros(len(left),bool)
        fringe=np.array([left.argmax()])
        while len(fringe):
            ids[fringe]=True;left[fringe]=False
            fringe=np.flatnonzero(left&adj[fringe].any(0))
        cc.append(np.flatnonzero(ids))
    return sorted(cc,key=len,reverse=True)
def U(d):
    rc=2.30
    r=d[d<rc]
    return float(np.sum(4*(r**-12-r**-6-rc**-12+rc**-6)-24*(rc**-7-2*rc**-13)*(r-rc)))
def structure(x):
    a=analyze(x)['summary']
    return dict(orient=a['n_distinct_exposed'],fcc=a['fcc'],hcp=a['hcp'],ordered=(a['fcc']+a['hcp'])/len(x),domains=a['n_grains'])
def row(p,s,st,check=True):
    code=p.stem;name,sign,level=code.split('_')
    x=s['x'];n=len(x);v=s['v']*(1 if sign=='p'else -1)
    with np.load(p)as z:d=dict(z)
    w=v+d['dv'];b=d['bx'];bv=d['bv'];r=(x-x.mean(0))@axis>0
    assert n==int(d['n'])
    assert np.allclose(d['t'],np.linspace(0,38.4,161),rtol=0.,atol=2e-14)
    assert all(np.isfinite(a).all() for a in d.values())
    dk=.5*(np.sum(w*w)-np.sum(v*v))/n
    assert abs(dk-d['dose'])<1e-12
    h=level.lstrip('hq');K=(w-w.mean(0))
    if h[0]!='a':assert abs(dk-int(h)/100)<1.e-12
    else:
        y=int(h[1:])/100*np.tanh(((x-x.mean(0))@axis)[:,None]/.65)*axis
        assert np.max(abs(d['dv']-(y-y.mean(0))))<1.e-12
    expect=(x-x.mean(0))@axis
    form=np.tanh(expect/.65)
    amp=np.dot(d['dv']@axis,form-form.mean())/np.sum((form-form.mean())**2)
    assert np.max(np.abs(d['dv']-amp*(form-form.mean())[:,None]*axis))<1e-12
    P0=np.sum(K[r]@axis);P1=np.sum((bv-bv.mean(0))[r]@axis)
    assert abs(P0-d['P'][0])<1e-8 and abs(P1-d['P'][-1])<1e-8
    dp=float(np.linalg.norm(np.sum(bv-w,0)));dl=float(np.linalg.norm(np.sum(np.cross(b,bv)-np.cross(x,w),0)))
    assert dp<1e-8 and dl<1e-7
    kin0=np.sum(K**2)*.5/n
    kin=d['Kbulk']+d['Kotherlong']+d['Kperp']
    assert abs(kin0-kin[0])<1e-10
    e=kin+d['U']
    assert max(abs(e-e[0]-d['drift']))<1e-10
    if check:
        rx=pdist(x);rb=pdist(b)
        ed=(U(rb)-U(rx)+.5*np.sum(bv*bv-w*w))/n
        assert abs(ed-d['drift'][-1])<1.e-9
        assert abs(np.sum((rx<=1.35)&(rb<=1.35))/np.sum(rx<=1.35)-d['S'][-1])<1.e-12
        for rad,k in [(2.3,'big'),(1.48,'core')]:
            assert len(getcomps(rb,rad)[0])==d[k][-1]
    late=slice(120,None)
    intact=bool(d['big'].min()>=.99*n and d['second'].max()<40)
    opened=bool(d['second'][late].min()>=.20*n)
    stop=np.where(d['P_norm'][:41]<=.1)[0]
    travel=float(np.mean(np.abs(d['P_norm'][late])))
    mech=intact and len(stop)>0 and travel<=.10 and dk>0
    post=structure(b)
    both=bool(mech and st['orient']>=2 and post['orient']>=2)
    sep=np.where(d['second']>=40)[0]
    return dict(code=code,key=name,source='repeat' if name.startswith('r') else 'G4' if name.startswith('3') and len(name)==5 else ('warm' if name.startswith('w')else 'cloud'),
        sign=sign,level=level,n=n,T=float(d['T']),dose=float(dk),A=float(amp),dt=float(d['step']),intact=int(intact),
        all_connected=int(d['big'].min()==n),split=int(opened),mechanical=int(mech),druse_both=int(both),
        minbig=int(d['big'].min()),mincore=int(d['core'].min()),big=int(d['big'][-1]),second=int(d['second'][-1]),maxsecond=int(d['second'].max()),
        split_time=round(.24*int(sep[0]),4) if len(sep) else None,
        t10=round(.24*int(stop[0]),4) if len(stop) and dk>0 else None,
        P0=float(P0),P9=float(d['P_norm'][40]) if dk>0 else None,Pend=float(P1/P0) if dk>0 else None,late=travel if dk>0 else None,
        S=float(d['S'][-1]),K0=float(d['Kbulk'][0]),K9=float(d['Kbulk'][40]),Kend=float(d['Kbulk'][-1]),
        transverse_gain=float(d['Kperp'][-1]-d['Kperp'][0]),otherlong_gain=float(d['Kotherlong'][-1]-d['Kotherlong'][0]),
        potential_gain=float(d['U'][-1]-d['U'][0]),G0=float(d['gap'][0]),Gmax=float(max(d['gap'])),Gend=float(d['gap'][-1]),
        max_drift=float(np.max(abs(d['drift']))),dP=dp,dL=dl,
        **st,**{'end_'+k:q for k,q in post.items()})
def main(partial):
    starts={p.stem:dict(np.load(p)) for p in sorted((ROOT/'starts').glob('*.npz')) if '.part' not in p.name}
    st={n:structure(s['x'])for n,s in starts.items()}
    for key,z in starts.items():
        ix=z['keep']
        assert (len(z['gx'])==1672 or key.startswith('r')) and len(z['fac'])==275
        assert np.array_equal(z['fx'][ix],z['x'])and np.array_equal(z['fv'][ix],z['v'])
        assert np.array_equal(getcomps(pdist(z['fx']),1.48)[0],ix)
    a=[]
    for p in sorted((ROOT/'cases').glob('*.npz')):
        if '.part' in p.name:continue
        key=p.stem.split('_')[0]
        if key in st:a.append(row(p,starts[key],st[key],not partial))
    groups=[]
    for key,sign,level in [('cloud','p','090'),('cloud','m','090'),('cloud','p','a215'),('warm','p','090'),('G4','p','090'),('repeat','p','090')]:
        block=[z for z in a if z['source']==key and z['level']==level and z['sign']==sign]
        if not block:continue
        u=dict(source=key,sign=sign,level=level,total=len(block),**{c:sum(k[c] for k in block)for c in ('intact','all_connected','split','mechanical','druse_both')},
           before_multi=sum(k['orient']>=2 for k in block),multi_intact=sum(k['orient']>=2 and k['intact'] for k in block),
           multi_mech=sum(k['orient']>=2 and k['mechanical'] for k in block))
        print(u,flush=True);groups.append(u)
    if not partial:
        assert [s['total'] for s in groups]==[24,24,24,8,16,7]
        assert len(a)==118,len(a)
    pilots=[]
    for p in sorted((ROOT/'pilot').glob('*.npz')):
        name,level=p.stem.split('_');d=np.load(p);start=np.load(ROOT/'input'/(name+'.npz'))
        cc=getcomps(pdist(d['bx']),2.30)
        pilots.append(dict(key=name,dose=float(level),n=len(start['x']),big=len(cc[0]),second=len(cc[1])if len(cc)>1 else 0))
    assert len(pilots)==40
    write('pilot',pilots);write('cases',a);write('groups',groups)
    print('total',len(a),'max drift, dP, dL',[max(z[k]for z in a)for k in ('max_drift','dP','dL')])
    trajectories=[]
    for r in a:
        d=np.load(ROOT/'cases'/(r['code']+'.npz'))
        vals={k:d[k] for k in d.files if d[k].shape==(161,)}
        for j in range(161):trajectories.append(dict(code=r['code'],**{k:float(v[j])for k,v in vals.items()}))
    write('time',trajectories)
    (OUT/'summary.json').write_text(json.dumps(dict(cases=a,groups=groups),indent=1,allow_nan=False))
if __name__=='__main__':main('--partial' in sys.argv)
