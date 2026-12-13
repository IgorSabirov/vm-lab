"""New calculation. Run from this directory with OPENBLAS_NUM_THREADS=1 python3 check.py"""
import csv, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
def check(file,h):
    assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==h
for line in Path('SHA256SUMS').read_text().splitlines():
    h,s=line.split(); check(s,h)
base=Path('input')
for item in json.loads((base/'manifest.json').read_text())['files']:
    if (base/item['path']).exists():check(base/item['path'],item['sha256'])
D=zipfile.ZipFile(base/'E002d.zip')
out=Path('results'); out.mkdir(exist_ok=True)
def save(name,items):
    with (out/name).open('w',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(items[0]));w.writeheader();w.writerows(items)
def mx(x):return float(np.max(np.abs(x)))
# Tensor order |n0,n1,n2;e01,e12,e02>. 2=L. h_ij=exp(i theta) |10><01|+h.c.
bits=np.indices((2,2,2)).reshape(3,-1)
edge=np.indices((3,3,3)).reshape(3,-1)
def obs(t,phi):
    occ=np.diagonal(t.reshape(216,216)).real.reshape(8,27).sum(axis=1)
    v=[.5*bits[2].dot(occ)]
    for e,(i,j) in enumerate(((0,1),(1,2),(0,2))):
        a=np.where((bits[i]==1)&(bits[j]==0))[0]
        b=a-2**(2-i)+2**(2-j)
        active=np.where(edge[e]==2)[0]
        z=t[b[:,None],active,a[:,None],active].sum()
        v.append(-2*(np.exp(-1j*np.pi*phi*(e==2))*z).imag)
    return np.array(v+[v[2]+v[3]])
def reduced(t):return np.trace(t,axis1=1,axis2=3),np.trace(t,axis1=0,axis2=2)
def product(n,e):return np.einsum('ij,kl->ikjl',n,e)
names=['F','I01','I12','I02','Jin']
rows=[]; anchor={}
for path in sorted(i for i in D.namelist() if i.endswith('/final.npz')):
    summary=json.loads(D.read(path[:-9]+'summary.json'))
    c=summary['case']
    with np.load(io.BytesIO(D.read(path)),allow_pickle=False) as z:h=z['rho']
    assert np.isfinite(h).all() and max(mx(h-h.conj().T),abs(np.trace(h)-1))<1e-10
    h=(h+h.conj().T)/2;h/=np.trace(h)
    t=h.reshape(8,27,8,27); n,e=reduced(t)
    deph=t*np.eye(27)[None,:,None,:]; nd,ed=reduced(deph)
    prod=product(n,e); dc=product(nd,ed)
    err=max(mx(n-nd),mx(ed-np.diag(np.diag(e))),*(mx(x-y) for m in (prod,dc) for x,y in zip(reduced(m),reduced(t if m is prod else deph))))
    st,sep,pr,cut=[obs(x,c['phi_over_pi']) for x in (t,deph,prod,dc)]
    err=max(err,mx(st-sep),mx(pr-cut),abs(st[0]-pr[0]))
    spec=np.linalg.eigvalsh(t.transpose(2,1,0,3).reshape(216,216))
    blockmin=np.linalg.eigvalsh(np.einsum('ikjk->kij',deph)).min()
    assert err<1e-10 and blockmin>-1e-10
    result={s:c[s] for s in ('model','label','id','dt','target','kind','gamma','phi_over_pi','detuning','dephasing')}
    result.update(error=err,neg=-spec[spec<0].sum(),min_block=blockmin,deph_change=mx(t-deph))
    for prefix,v in zip(('orig','sep','prod','sep_prod'),(st,sep,pr,cut)):
        result.update({prefix+'_'+key:x for key,x in zip(names,v)})
    result.update(flip01=st[1]>1e-8 and pr[1]<-1e-8,flip12=st[2]>1e-8 and pr[2]<-1e-8,drop=1-pr[-1]/st[-1])
    rows.append(result)
    if c['kind']=='base' and c['phi_over_pi']==.5 and c['detuning']==0 and c['dephasing']==.05:
        anchor[c['model'],c['dt']]=np.stack([st,pr],axis=1)
assert len(rows)==184
save('matrix.csv',rows)
print('max invariance error',max(r['error'] for r in rows))
for key,v in anchor.items():print(key,v)
for m in ('QS','RR_QS'):
    for dt in (.005,.01):
        g=[r for r in rows if r['model']==m and r['dt']==dt]
        print(m,dt,len(g),'flip01,12,both',sum(r['flip01'] for r in g),sum(r['flip12'] for r in g),sum(r['flip01'] and r['flip12'] for r in g),'Jin drop',min(r['drop'] for r in g),max(r['drop'] for r in g))
def conditions(q):
    return tuple(q[key] for key in ('model','kind','target','gamma','phi_over_pi','detuning','dephasing'))
fine={conditions(q):q for q in rows if q['dt']==.005}
assert len(fine)==112
coarse=[q for q in rows if q['dt']==.01]
assert all(fine[conditions(q)]['flip01']==q['flip01'] and fine[conditions(q)]['flip12']==q['flip12'] for q in coarse)
print('coarse matched',len(coarse))
for m in ('QS','RR_QS'):
    for g in (.05,.25):
        a=[q for q in fine.values() if q['model']==m and q['dephasing']==g]
        print(m,g,len(a),sum(q['flip01'] and q['flip12'] for q in a))
res=[]
for path in sorted(base.glob('*_case.json')):
    case=json.loads(path.read_text()); m=case['case']['model'];expected=case['result']
    with np.load(base/(case['id']+'_series.npz'),allow_pickle=False) as f:
        for kind in ['fine','coarse','reference']:
            t=f[kind+'_time'];flux=f[kind+'_flux'];raw=f[kind+'_raw']
            assert np.isfinite(raw).all() and np.isfinite(flux).all()
            table=dict(zip(f['names'],raw[0].real))
            start=np.array([table[a] for a in ('F','current_0','current_1','current_2','J_h')])
            assert mx(start[2]+start[3]-start[4])<1e-10
            marginal=max(abs(table[x][1]-table[x][0]) for x in table if x.startswith(('node_','edge_L','mask_')) or x in ('source','F'))
            cross=mx(start-anchor[m,float(f[kind+'_dt'])]) if m in ('RR_QS','QS') else None
            assert marginal<1e-10 and (cross is None or cross<1e-6)
            y=flux[:,1]-flux[:,0]; F0=flux[0,0]; i=y.argmax(); j=y.argmin()
            zero=np.flatnonzero((y[:-1]<0)&(y[1:]>0))[0]; dt=t[1]
            tzero=t[zero]-dt*y[zero]/(y[zero+1]-y[zero])
            av=np.trapezoid(abs(y),t)/(t[-1]*F0)
            if kind=='fine':
                assert max(abs(av-expected['primary']['value']),abs(y[i]/F0-expected['peak_relative']),abs(t[i]-expected['time_peak']),abs(np.trapezoid(y,t)-expected['signed_area']))<1e-10
            slope=.5*((start[4,1]-start[4,0])-(start[0,1]-start[0,0]))
            diff=y[:5].dot(np.array([-25,48,-36,16,-3]))/(12*dt)
            res.append(dict(model=m,mode=kind,id=case['id'],F0=F0,dt=dt,initial_diff=y[0],J0=start[4,0],Jprod=start[4,1],drop=1-start[4,1]/start[4,0],slope=slope,slope_forward=diff,err_slope=abs(slope-diff),t_min=t[j],min_rel=y[j]/F0,crossing=tzero,t_peak=t[i],peak_rel=y[i]/F0,relative_abs_mean=av,signed_area=np.trapezoid(y,t),obs_marginal_error=marginal,vs_E002d=cross))
            if kind=='fine':print(res[-1])
save('dynamics.csv',res)
