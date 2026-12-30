"""R131 late-radiation matching. Run from echo/base."""
import sys,os,csv,json
sys.path.insert(0,os.getcwd())
from pathlib import Path
from itertools import product
from collections import defaultdict
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from scipy.optimize import brentq
import numpy as np
import coupling as c
from coupling import e
OUT=Path('../../results')
OUT.mkdir(exist_ok=True)
W=.02230
MASKS=(0,4,8,12,15)
PERIODS=(.5,1.,2.)
def delta(a,b):return list(1.e6*np.log(a[:4]/b[:4]))
def dump(name,head,rows):
    with (OUT/('match_'+name+'.csv')).open('w',newline='')as f:
        w=csv.writer(f);w.writerow(head.split())
        for row in rows:
            assert len(row)==len(head.split()),(name,head,row)
            w.writerow(row)
def vectors():
    cuts=[];route=[]
    for w,s in product('AB',[1,-1]):
        for m in (MASKS if (w,s)==('A',1) else (12,15)):
            u=defaultdict(Fraction)
            for i in range(24):
                p=c.prob(w,i,s,m&3,'main',24)
                x=c.E[w,s,i];y=c.E[w,s,(i+s)%24]
                z=x+p*(y-x)
                letters=c.motif(w,i)
                cuts.append([w,s,m,c.name(m),i,letters,p,x,y,z])
                for j in range(8):
                    a=c.markers[letters,j] if m&4 else c.ref
                    route.append([w,s,m,i,j,int(a is not None),a,z if a is not None else 0])
                    if a is not None:u[a]+=z
            t,b,tot=c.series(w,s,m)
            assert list(sorted(u))==list(t) and sum(u.values())==tot
            assert all(float(u[k]/4608)==v for k,v in zip(t,b))
    dump('cuts','word sign mask label cut letters p E E_next expected',cuts)
    dump('route','word sign mask cut phase accepted periods units',route)
def solve(q):
    rows=defaultdict(list)
    count=0
    @lru_cache(None)
    def run(w,s,m,lam,f,tab='L',age=None):
        nonlocal count
        count+=1
        t,b,tot=c.series(w,s,m)
        if age is not None:t=np.array([float(age)]);b=np.array([float(tot/4608)])
        res,k=e.solve(w,w=W,F=f,lam=lam,q=q,table=tab,law=(t,b),birth=c.begin if m&8 else 0.,details=True)
        assert res[4]<1e-8 and res[9]<1e-11 and res[10]<3e-13
        assert np.isclose(b.sum(),float(tot/4608),atol=3e-16,rtol=0.)
        return res,k,t,b,tot
    @lru_cache(None)
    def match(w,s,m,lam,target,age=None):
        def fun(a):return run(w,s,m,lam,a,'L',age)[0][3]-target
        if abs(fun(1.))<1e-13:return 1.
        hi=2.
        if fun(hi)<0:hi=4.
        p0,p1,p2=fun(0.),fun(1.),fun(hi)
        assert p0<=0<=p2 and p0<p1<p2
        f=brentq(fun,0,hi,xtol=3e-12,rtol=2e-13)
        rows['roots'].append([w,s,m,lam,q,age,target,hi,p0,p1,fun(2.),p2,f,fun(f)])
        return f
    def rec(w,s,m,lam,mode,tab,f=1.,target=None,age=None):
        if target is not None:f=match(w,s,m,lam,target,age)
        name=f'{w}{"+" if s>0 else "-"}_{m}_{mode}_{lam}_{tab}_{q}'
        y,k,t,b,units=run(w,s,m,lam,f,tab,age)
        resid=y[3]-target if target is not None else None
        assert resid is None or abs(resid)<2e-9
        rows['runs'].append([name,w,s,m,c.name(m),mode,tab,q,lam,f,target,resid,*y[:4],str(units),float(b.sum()*f),float(t@b/b.sum()*lam),min(k),max(k),y[11],y[4],y[9]])
        if tab=='L':
            rows['events'].extend([[name,idx,tt,float(tt*lam),float(ww*f),temp]for idx,(tt,ww,temp)in enumerate(zip(t,b,k))])
        else:
            yl,kl,*_=run(w,s,m,lam,f,'L',age)
            assert np.array_equal(kl,k) and yl[3]==y[3]
        return y,f,name
    def core(m,lam=1.,f=1.,tab='L'):return run('A',1,m,lam,f,tab)[0]
    common=core(0)[3]
    for tab in 'LR':
        b={}
        for m in MASKS:
            for mode,target in [('raw',None),('own',core(m)[3]),('common',common)]:
                for l in (1.,.5,2.):
                    a,f,key=rec('A',1,m,l,mode,tab,target=target)
                    b[m,mode,l]=(a,f,key)
                    base,_,k=b[m,mode,1.]
                    rows['period'].append(['A',1,tab,q,m,c.name(m),mode,l,f,target,a[3],*delta(a,base),key,k])
        for l in PERIODS:
            for mode in ('raw','own','common'):
                for m,n,label in [(4,0,'M'),(8,0,'H'),(12,0,'joint'),(15,12,'color')]:
                    a,fa,ka=b[m,mode,l];p,fp,kp=b[n,mode,l]
                    rows['mask'].append([tab,q,l,mode,label,fa,fp,*delta(a,p),a[5]-p[5],ka,kp])
                v=[b[m,mode,l][0] for m in [12,8,4,0]]
                dd=np.array(delta(v[0],v[1]))-delta(v[2],v[3])
                rows['MH'].append([tab,q,l,mode,*dd,*[b[m,mode,l][2]for m in (12,8,4,0)]])
            for m in (4,12):
                a,_,ka=b[m,'raw',l]
                t,u,tot=c.series('A',1,m);mean=float(t@u/u.sum())
                for mode in ('point','pointNeff'):
                    y,f,ky=rec('A',1,m,l,mode,tab,age=mean,target=a[3]if mode=='pointNeff' else None)
                    rows['shape'].append([tab,q,l,c.name(m),mode,mean*l,f,y[5],np.sqrt(a[5]*a[6]),*delta(a,y),ka,ky])
        half,_,kh=rec('A',1,0,1.,'half',tab,.5)
        rows['mask'].append([tab,q,1.,'raw','half',.5,1.,*delta(half,core(0,tab=tab)),half[5]-core(0,tab=tab)[5],kh,b[0,'raw',1.][2]])
        for w,s in product('AB',[1,-1]):
            if (w,s)==('A',1):base,_,kb=b[12,'raw',1.]
            else:base,_,kb=rec(w,s,12,1.,'raw',tab)
            um=c.series(w,s,12)[2];uv=c.series(w,s,15)[2]
            assert um=={'A':385,'B':341}[w]
            for mode in ('raw','dose','neff'):
                if (w,s,mode)==('A',1,'raw'):a,f,ka=b[15,'raw',1.]
                else:a,f,ka=rec(w,s,15,1.,mode,tab,f=float(um/uv)if mode=='dose' else 1.,target=base[3]if mode=='neff'else None)
                rows['color'].append([w,s,tab,q,mode,f,float(uv)*f,float(um),a[3],base[3],*delta(a,base),ka,kb])
                if mode=='dose':assert abs(f*float(uv)-float(um))<1e-12
    return rows,count
headers={
'runs':'id word sign mask label mode table q lam F target_Neff residual D5 Yp Li10 Neff units_at_F1 dose mean_s Tmin_keV Tmax_keV birth_keV mass_error continuity_error',
'roots':'word sign mask lam q age_P target_Neff bracket_hi err0 err1 err2 err_hi F residual',
'period':'word sign table q mask label mode lambda F Neff_target Neff D Y Li dNeff run ref',
'mask':'table q lam mode label F F_ref D Y Li dNeff delta_Tmax_keV run ref',
'MH':'table q lam mode D Y Li dNeff MH H M QD',
'color':'word sign table q mode F units MH_units Neff MH_Neff D Y Li dNeff run ref',
'shape':'table q lam mask mode mean_s Fpoint Tpoint_keV Tgeom_keV D Y Li dNeff profile point',
'events':'id index periods age_s fraction T_keV'}
def main():
    c.full()
    vectors()
    rows=defaultdict(list)
    with ProcessPoolExecutor(int(os.environ.get('MATCH_WORKERS',3)))as pp:
        count=0
        for data,n in pp.map(solve,(800,1600,3200)):
            for k,v in data.items():rows[k]+=v
            count+=n
    for k,h in headers.items():dump(k,h,rows[k])
    assert len(set(r[0] for r in rows['runs']))==len(rows['runs'])
    summary=dict(n_calls=count,n_runs=len(rows['runs']),n_roots=len(rows['roots']),
                 max_error=max(abs(v[-1]) for v in rows['roots']),
                 min_F=min(v[9] for v in rows['runs']),max_F=max(v[9]for v in rows['runs']))
    for k in ('period','color','shape','mask','MH'):
        hh=headers[k].split();jq=hh.index('q');j=hh.index('D')
        ar=[np.array([r[j:j+3]for r in rows[k]if r[jq]==q])for q in (800,1600,3200)]
        summary[k+'_max_delta_q']=np.max(abs(np.diff(np.array(ar),axis=0)),axis=(1,2)).tolist()
    print(summary,flush=True)
    (OUT/'match_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
def geometric(q):
    # Extra sensitivity check at fixed nominal dose. Age is solved, temperature derived from a previous full profile.
    rows=[];count=0
    runs={r['id']:r for r in e.read(OUT/'match_runs.csv')}
    for lam,m in product(PERIODS,(4,12)):
        w,s='A',1
        t,b,units=c.series(w,s,m)
        def full(tab):return runs[f'A+_{m}_raw_{lam}_{tab}_{q}']
        target=np.sqrt(float(full('L')['Tmin_keV'])*float(full('L')['Tmax_keV']))
        @lru_cache(None)
        def point(age,tab='L'):
            nonlocal count
            count+=1
            y,k=e.solve(w,w=W,lam=lam,q=q,F=1.,table=tab,law=(np.array([age]),np.array([float(units/4608)])),birth=c.begin if m&8 else 0.,details=True)
            assert y[4]<1e-8 and y[9]<1e-11 and y[10]<3e-13
            return y
        age=brentq(lambda age:point(age)[5]-target,float(t.min()),float(t.max()),xtol=2e-10)
        for tab in 'LR':
            r=full(tab)
            y=point(age,tab)
            x=np.array([float(r[k])for k in ['D5','Yp','Li10','Neff']])
            assert abs(y[5]-target)<2e-9
            rows.append([tab,q,lam,c.name(m),r['id'],age*lam,float(units/4608),target,y[5],y[5]-target,*y[:4],*delta(x,y)])
    return rows,count
def extra():
    with ProcessPoolExecutor(int(os.environ.get('MATCH_WORKERS',3)))as pp:
        data=list(pp.map(geometric,(800,1600,3200)))
    allrows=sum([r for r,n in data],[])
    dump('geometric','table q lam mask profile age_s dose Tgeom_keV Tpoint_keV dT_keV D5 Yp Li10 Neff D Y Li dNeff',allrows)
    ar=np.array([[v[-4:-1]for v in r] for r,n in data])
    summary=dict(n_calls=sum(n for r,n in data),n_comparisons=len(allrows),max_abs_dT_keV=max(abs(v[9])for v in allrows),max_delta_q=np.max(abs(np.diff(ar,axis=0)),axis=(1,2)).tolist())
    (OUT/'match_geometric.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary,flush=True)
if __name__=='__main__':
    if '--geometric-only' not in sys.argv:main()
    extra()
