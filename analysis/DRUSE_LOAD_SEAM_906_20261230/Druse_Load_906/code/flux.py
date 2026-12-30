"""Inter-group impulse from shifted LJ forces and a velocity-Verlet balance.
Use python code/flux.py and python code/flux.py verify from the package.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import json,csv,sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

BASE=Path(__file__).resolve().parents[1]
OUT=BASE/'flux'
RC=2.3
DT=.004
M=2400
AXIS=np.array([1.,.2,.1]); AXIS/=np.linalg.norm(AXIS)
FC=24*(2*RC**-13-RC**-7)

def require(ok,label):
    if not ok:
        raise ValueError(label)

def write(name,rows):
    with (OUT/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def analytic(x,plus,minus,full=False):
    # dr always points from the particle with label minus to that with label plus.
    a=x[plus]
    b=x[minus]
    if full:
        i,j=np.nonzero(cdist(a,b)<RC)
    else:
        links=cKDTree(a).sparse_distance_matrix(cKDTree(b),RC,output_type='ndarray')
        i,j=links['i'],links['j']
    dx=a[i]-b[j]
    r=np.sqrt((dx*dx).sum(axis=1))
    q=1/r
    f=dx*((24*q**7*(2*q**6-1)-FC)*q)[:,None]
    return plus[i],minus[j],f

def eff(w):
    w=np.asarray(w,dtype=float)
    return float(w.sum()**2/(w@w)) if np.any(w) else 0.

def side_stats(plus,minus,load,change):
    # For both sides G is oriented as force on plus. Within each side, every
    # crossing pair credits one atom. Never add up both sides to obtain J.
    out={}
    for side,ids,sgn in [('p',plus,1),('m',minus,-1)]:
        oppose,drive=load[ids].T
        signed=drive-oppose
        inner=sgn*change[ids]-signed
        out.update({side+'_'+k:v for k,v in dict(
            touched=int(np.count_nonzero(drive+oppose)),opp_count=int(np.count_nonzero(oppose)),
            eff_opp=eff(oppose), eff_absnet=eff(np.abs(signed)),
            eff_whole=eff(abs(change[ids])),inner_abs=float(np.abs(inner).sum()),
            net_impulse=float(signed.sum())).items()})
    return out

def snapshot(tag,t,x,v,plus,minus):
    from engine import comps
    parts=comps(x,RC)
    label=np.zeros(len(x),bool);label[plus]=True
    i,j,f=analytic(x,plus,minus,full=True)
    rank=np.empty(len(x),int)
    for k,part in enumerate(parts):rank[part]=k
    require(np.array_equal(rank[i],rank[j]),(tag,t,'inter-component contact'))
    out=[]
    for k,part in enumerate(parts):
        mask=rank[i]==k
        out.append(dict(tag=tag,t=t,rank=k,N=len(part),Np=int(label[part].sum()),
            Nm=int((~label[part]).sum()),cross_pairs=int(mask.sum()),
            Fp=float(f[mask].sum(0)@AXIS),mean_speed_axis=float(v[part].mean(0)@AXIS)))
    return out

def start(tag):
    a,s,d=tag.split('_')
    with np.load(BASE/'starts'/f'{a}.npz') as z:
        x=z['x']
        v=z['v']*(1 if s=='p' else -1)
    with np.load(BASE/('alternative' if tag.endswith('_075') else 'cases')/f'{tag}.npz') as z:
        dv=z['dv']
    u=(x-x.mean(0))@AXIS
    plus=np.flatnonzero(u>0)
    minus=np.flatnonzero(u<=0)
    return x,v,dv,u,plus,minus

def simulate(tag):
    from engine import MD
    x,v,dv,u,plus,minus=start(tag)
    v0=v+dv
    n=len(x)
    kick=float(dv[plus].sum(0)@AXIS)
    require(kick>0,(tag,'positive impulse expected'))
    m=MD(x,v0,DT)
    fn=[]; windows=[]; atoms=[]; parts=[]
    old_force=None
    cum=np.zeros(3)
    cum_load=np.zeros((n,2))
    times=[]
    xs=[];vs=[];fs=[]
    p0=v0[plus].sum(0)
    mu=len(plus)*len(minus)/n
    rel0=float(mu*((v0[plus].mean(0)-v0[minus].mean(0))@AXIS))
    deep=np.abs(u)>=np.median(abs(u))
    deep_groups=[(ids[deep[ids]],ids[~deep[ids]]) for ids in [plus,minus]]
    deep_cum=np.zeros(2)
    first=np.full(n,-1);last=first.copy()
    seen=np.zeros(n,int)
    pair_load=np.zeros((n,n,2))
    nsampled=0
    b0=0; block_load=cum_load.copy();block_v=v0
    for k in range(M+1):
        if k:m.run(1)
        x1=m.get('x');v1=m.get('v');f1=m.get('f')
        i,j,f=analytic(x1,plus,minus)
        fsum=f.sum(0)
        lmp=f1[plus].sum(0)
        p=v1[plus].sum(0)
        pp=v1[minus].sum(0)
        fp=f@AXIS
        q=np.stack([np.maximum(-fp,0),np.maximum(fp,0)],axis=1)
        weight=.5*DT if k in (0,M) else DT
        # Pair (i,j) occurs only once at each instant.
        pair_load[i,j]+=q*weight
        loads=np.column_stack([np.bincount(i,w,minlength=n)+np.bincount(j,w,minlength=n) for w in q.T])
        active=np.flatnonzero(loads.sum(1)>0)
        first[active[first[active]<0]]=k
        last[active]=k
        seen[active]+=1
        if k:
            cum+=.5*DT*(old_force+fsum)
            cum_load+=.5*DT*(prev_load+loads)
        old_force=fsum
        prev_load=loads
        deep_force=np.array([analytic(x1,D,I)[2].sum(0)@AXIS for D,I in deep_groups])
        if k:deep_cum+=.5*DT*(deep_prev+deep_force)
        deep_prev=deep_force
        deep_stats={}
        for h,(D,I) in enumerate(deep_groups):
            s=1-2*h
            direct=s*float((cum_load[D,1]-cum_load[D,0]).sum())
            observed=float((v1[D]-v0[D]).sum(0)@AXIS)
            require(abs(observed-direct-deep_cum[h])<1.e-8,(tag,k,h,'depth balance'))
            key='pd_' if h==0 else 'md_'
            deep_stats.update({key+'dp':observed,key+'direct':direct,key+'same':float(deep_cum[h]),
                               key+'F_same':float(deep_force[h])})
        opp,drive=cum_load[plus].sum(0)
        require(abs((drive-opp)-cum@AXIS)<1e-8,(tag,k,'direct load'))
        fn.append(dict(tag=tag,k=k,t=round(k*DT,6),pairs=len(i),Np_active=int(np.count_nonzero(loads[plus].sum(1))),
            Nm_active=int(np.count_nonzero(loads[minus].sum(1))),Fplus=float(fsum@AXIS),Flammps=float(lmp@AXIS),
            opposing=float(q[:,0].sum()),driving=float(q[:,1].sum()),Pplus=float(p@AXIS),Pminus=float(pp@AXIS),
            vrel=float((p/len(plus)-pp/len(minus))@AXIS),integral=float(cum@AXIS),dp=float((p-p0)@AXIS),
            gross_opp=float(opp),gross_drive=float(drive),net_fraction=float(-cum@AXIS/kick),
            err_F=float(np.linalg.norm(fsum-lmp)),err_P=float(np.linalg.norm(cum-p+p0)),
            P_rel=float(mu*((p/len(plus)-pp/len(minus))@AXIS)),**deep_stats))
        if k%60==0:
            times.append(k);xs.append(x1);vs.append(v1);fs.append(lmp)
            nsampled+=1
        if k and k%600==0:
            z=cum_load-block_load
            delta=(v1-block_v)@AXIS
            opp,drive=z[plus].sum(0)
            windows.append(dict(tag=tag,start=round(b0*DT,6),end=round(k*DT,6),gross_opp=float(opp),
                gross_drive=float(drive),J=float(drive-opp),dp=float(delta[plus].sum()),
                net_fraction=float((opp-drive)/kick),**side_stats(plus,minus,z,delta)))
            block_load=cum_load.copy();block_v=v1;b0=k
    end=x1;w=v1
    parts+=snapshot(tag,9.6,end,w,plus,minus)
    m.run(7200)
    final=m.get('x');vf=m.get('v')
    m.close()
    with np.load(BASE/('alternative' if tag.endswith('_075') else 'cases')/f'{tag}.npz') as z:
        require(np.array_equal(final,z['bx']) and np.array_equal(vf,z['bv']),(tag,'trajectory at 38.4'))
        require(np.max(abs(np.array([q['P_rel'] for q in fn[::60]])-z['P'][:41]))<1.e-8,(tag,'archive P_rel'))
    parts+=snapshot(tag,38.4,final,vf,plus,minus)
    np.savez_compressed(OUT/f'{tag}_frames.npz',k=times,x=xs,v=vs,Fplus=fs)
    delta=(w-v0)@AXIS
    A,B=np.nonzero(pair_load.sum(2))
    pair_summary=[dict(tag=tag,p=i,m=j,opp=pair_load[i,j,0],drive=pair_load[i,j,1],
                       J=pair_load[i,j,1]-pair_load[i,j,0]) for i,j in zip(A,B)]
    for idx in range(n):
        opp,drive=cum_load[idx]
        sign=1 if u[idx]>0 else -1
        direct=sign*(drive-opp)
        atoms.append(dict(tag=tag,id=idx,side=sign,u0=u[idx],deep=int(deep[idx]),kick=dv[idx]@AXIS,
            direct=direct,opp=opp,drive=drive,within=delta[idx]-direct,dp=delta[idx],
            first_step=first[idx],last_step=last[idx],active_frames=seen[idx]))
    require(max(q['err_F'] for q in fn)<1.e-8, (tag,'F balance'))
    require(max(q['err_P'] for q in fn)<1.e-8, (tag,'P balance'))
    t=fn[-1]; peak=max(fn,key=lambda r:r['net_fraction'])
    depth={}
    for h,(D,I) in enumerate(deep_groups):
        key='pd_' if h==0 else 'md_'
        depth[key+'N']=len(D)
        depth[key+'touched']=int((seen[D]>0).sum())
        depth[key+'dp']=t[key+'dp']
        depth[key+'direct']=t[key+'direct']
        depth[key+'same']=t[key+'same']
        depth[key+'maxerr']=max(abs(r[key+'dp']-r[key+'direct']-r[key+'same']) for r in fn)
    depth['median_abs_u']=float(np.median(abs(u)))
    depth['P_rel0']=rel0
    depth['P_rel96']=t['P_rel']
    depth['P_ratio96']=t['P_rel']/rel0
    depth['J_to_Prel']=-t['integral']/rel0
    summary=dict(tag=tag,N=n,Np=len(plus),Nm=len(minus),Pp_before=float(v[plus].sum(0)@AXIS),
        Jkick=kick,Pp0=fn[0]['Pplus'],Pp96=t['Pplus'],J=t['integral'],dp=t['dp'],
        J_to_kick=t['net_fraction'],peak_fraction=peak['net_fraction'],t_peak=peak['t'],
        vrel0=fn[0]['vrel'],vrel96=t['vrel'],pairs0=fn[0]['pairs'],pairs96=t['pairs'],
        pairs384=sum(r['cross_pairs'] for r in parts if r['t']==38.4),distinct_pairs=len(A),
        gross_opp=t['gross_opp'],gross_drive=t['gross_drive'],max_err_F=max(q['err_F'] for q in fn),
        max_err_P=max(q['err_P'] for q in fn),nsampled=nsampled,**side_stats(plus,minus,cum_load,delta),**depth)
    for name,rows in [('steps',fn),('windows',windows),('atoms',atoms),('pairs',pair_summary),('components',parts)]:
        write(f'{tag}_{name}.csv',rows)
    return summary

def read(tag,label):
    with (OUT/f'{tag}_{label}.csv').open(encoding='utf-8',newline='') as f:
        rows=list(csv.DictReader(f))
    require(all(r['tag']==tag for r in rows),(tag,label,'wrong tags'))
    return {k:np.array([float(r[k]) for r in rows]) for k in rows[0] if k!='tag'}

def verify(summary):
    for s in summary:
        tag=s['tag']
        x,v,dv,u,plus,minus=start(tag)
        fn=read(tag,'steps')
        at=read(tag,'atoms')
        pw=read(tag,'pairs')
        win=read(tag,'windows')
        parts=read(tag,'components')
        require(np.array_equal(fn['k'],np.arange(M+1)),(tag,'steps'))
        require(np.array_equal(at['id'],np.arange(len(x))),(tag,'atom IDs'))
        require(np.all(at['side'][plus]==1) and np.all(at['side'][minus]==-1),(tag,'labels'))
        require(np.array_equal(at['deep'],np.abs(u)>=np.median(abs(u))),(tag,'deep labels'))
        def close(a,b,where):
            require(np.max(abs(np.array(a)-b))<1e-8,(tag,where))
        def integ(a):
            return np.r_[0,.5*DT*np.cumsum(a[1:]+a[:-1])]
        close(fn['t'],DT*fn['k'],'time')
        close(fn['Pplus']-fn['Pplus'][0],fn['integral'],'Pplus')
        close(fn['Pminus']-fn['Pminus'][0],-fn['integral'],'Pminus')
        close(fn['P_rel']-fn['P_rel'][0],fn['integral'],'P_rel')
        close(fn['Fplus'],fn['Flammps'],'forces')
        close(integ(fn['Fplus']),fn['integral'],'integral')
        close(integ(fn['opposing']),fn['gross_opp'],'opposing integral')
        close(integ(fn['driving']),fn['gross_drive'],'driving integral')
        close(fn['gross_drive']-fn['gross_opp'],fn['integral'],'signs')
        close(np.diff(fn['integral'][::600]),win['J'],'windows')
        close(win['dp'],win['J'],'window momenta')
        close(fn['integral'][-1],s['J'],'summary')
        close(pw['J'].sum(),s['J'],'direct pairs')
        close(at['direct']+at['within'],at['dp'],'atom balance')
        for idx,key,col,sgn in [(plus,'pd_','p',1),(minus,'md_','m',-1)]:
            close(at['within'][idx].sum(),0.,key+' internal')
            close(at['direct'][idx].sum(),sgn*s['J'],key+' cross')
            D=idx[at['deep'][idx]==1]
            close(fn[key+'dp'],fn[key+'same']+fn[key+'direct'],key+' dp')
            close(integ(fn[key+'F_same']),fn[key+'same'],key+' same-side force')
            close(fn[key+'same'][-1],at['within'][D].sum(),key+' same')
            close(fn[key+'direct'][-1],at['direct'][D].sum(),key+' direct')
            for name in ['opp','drive']:
                z=np.bincount(pw[col].astype(int),weights=pw[name],minlength=len(x))
                close(z[idx],at[name][idx],key+name)
        with np.load(BASE/('alternative' if tag.endswith('_075') else 'cases')/f'{tag}.npz') as case:
            close(fn['P_rel'][::60],case['P'][:41],'P sampled')
            for t,k in [(9.6,40),(38.4,160)]:
                mask=parts['t']==t
                close(sum(parts['N'][mask]),len(x),'component coverage')
                close(max(parts['N'][mask]),case['big'][k],'largest component')
        with np.load(OUT/f'{tag}_frames.npz') as f:
            k=f['k'];xx=f['x'];ww=f['v'];ff=f['Fplus']
        require(np.array_equal(k,np.arange(0,M+1,60)),(tag,'sample grid'))
        close(xx[0],x,'start x')
        close(ww[0],v+dv,'start v')
        close((ww[-1]-ww[0])@AXIS,at['dp'],'atom displacement in momentum')
        for r,q in enumerate(k):
            i,j,force=analytic(xx[r],plus,minus,full=True)
            close(force.sum(0),ff[r],'dense force')
            close(ff[r]@AXIS,fn['Fplus'][q],'dense projection')
            close(ww[r,plus].sum(0)@AXIS,fn['Pplus'][q],'sampled Pplus')
            close(len(i),fn['pairs'][q],'dense pairs')
        print(tag,'2401 samples, 41 dense checks, forces, momenta and ledgers OK',flush=True)

def main():
    global OUT
    args=sys.argv[1:]
    if len(args)==2 and args[0] in ('one','verify'):
        name=args[1]
        require(name.replace('_','').isalnum() and name.count('_')==2,'case code')
        tags=[name]
        OUT=OUT/name
    else:
        require(args in ([],['verify']),'usage: flux.py [verify | one TAG | verify TAG]')
        tags=(BASE/'pair.txt').read_text().split()
        require(len(tags)==2,'pair.txt')
    if args and args[0]=='verify':
        rows=json.loads((OUT/'summary.json').read_text())
    else:
        OUT.mkdir(exist_ok=True,parents=True)
        rows=[]
        for tag in tags:
            r=simulate(tag)
            rows.append(r)
            print(r,flush=True)
        write('summary.csv',rows)
        (OUT/'summary.json').write_text(json.dumps(rows,indent=2)+'\n')
    require([r['tag'] for r in rows]==tags,'case names')
    verify(rows)

if __name__=='__main__':
    main()
