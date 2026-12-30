"""Noncommutation of conditional expectation with BBN, R131."""
import os,sys
sys.path.insert(0,os.getcwd())
from pathlib import Path
import engine as e
import coupling as c
from fractions import Fraction as F
from collections import defaultdict
import itertools,numpy as np,io,csv,json,gzip
from concurrent.futures import ProcessPoolExecutor
D=Path('../../results')
cuts={(r['word'],int(r['sign']),r['case'],int(r['cut'])):F(r['mean_shift']) for r in e.read('../results/bridge_cuts.csv')}
old={(r['word'],int(r['sign']),r['table'],int(r['q']),r['case']):np.array([float(r[k])for k in ('D5','Yp','Li10')]) for r in e.read('../results/bridge_runs.csv')}
I=range(24)
def vectors(w,s,name):
    L=[c.E[w,s,i]for i in I];R=[c.E[w,s,(i+s)%24]for i in I]
    p=[F(0) if name=='MH' else cuts[w,s,name,i]for i in I]
    v=[a+(b-a)*q for a,b,q in zip(L,R,p)]
    def branch(x):return tuple(R[i] if x[i]else L[i]for i in I)
    def allplans():
        yield 'pre','mean',F(1),tuple(v)
        for k,b in enumerate([L,R]):
            f=[q if k else 1-q for q in p]
            z=sum(f)/24
            if z:yield 'two',str(k),z,tuple(t*n/z for t,n in zip(f,b))
            for i in I:
                if not f[i]:continue
                u=[0]*24;u[i]=24*b[i]
                yield 'cut',f'{i}_{k}',f[i]/24,tuple(u)
                u=v.copy();u[i]=b[i]
                yield 'isolated',f'{i}_{k}',f[i]/24,tuple(u)
        t=sorted(set([F(0),F(1),*p]))
        for x,y in zip(t,t[1:]):
            yield 'common',f'{x}_{y}',y-x,branch([x<q for q in p])
        if w=='B' and s==-1 and name in ('MH','real_minus','echo_ab','echo_q'):
            z=[i for i in I if 0<p[i]<1 and L[i]!=R[i]]
            assert len(z)<=3
            for b in itertools.product((0,1),repeat=len(z)):
                u=[q==1 for q in p];a=F(1)
                for i,j in zip(z,b):
                    u[i]=j;a*=p[i] if j else 1-p[i]
                yield 'independent','bits'+''.join(map(str,b)),a,branch(u)
    allr=defaultdict(list)
    for m,k,a,u in allplans():allr[m].append((k,a,u))
    for m,group in allr.items():
        assert sum(a for k,a,u in group)==1
        assert all(sum(a*u[i]for k,a,u in group)==v[i]for i in I)
    return allr

def one(job, plans=vectors, checks=True):
    w,s,tab,q=job
    idx=(w,s,tab,q)
    key=f'{w}{s}_{tab}_{q}'
    rows=[];path=[];hist=[];mid=[];scores=[];eventlog=[]
    times=sorted({t for i in I for h in range(8) if (t:=c.markers[c.motif(w,i),h])is not None})
    T=np.array(times)
    windows=[[]for t in T]
    for i in I:
        for j in range(8):
            a=c.markers[c.motif(w,i),j]
            if a is not None:windows[times.index(a)].append(i)
    store={};event_store={};errs=[];count=0;cache={}
    def run(u):
        if u in store:return store[u]
        weights=tuple(sum(u[i]for i in ids)for ids in windows)
        if weights not in event_store:
            h=key+'_'+str(len(event_store))
            ww=np.array([float(n/4608)for n in weights])
            res,kt=e.solve(w,w=.02230,F=1.,lam=1.,q=q,table=tab,law=(T,ww),birth=c.begin,details=True)
            assert res[4]<1e-8 and res[9]<1e-10 and res[10]<3e-13
            hist.append([h,*idx,ww.sum(),*res[:4],res[11]])
            for age,b,t in zip(T,ww,kt):
                if b:eventlog.append([h,age,b,t])
            event_store[weights]=h,res[:3]
        store[u]=event_store[weights]
        return store[u]
    tests=[('color','real_minus','MH'),('echo','echo_ab','echo_q')]
    if checks and w=='A' and s==-1:tests.append(('blind_deph','real_minus','real_deph'))
    if checks and w=='B' and s==-1:tests.append(('blind_conj','i_minus','i_conj'))
    for name in dict.fromkeys(x for r in tests for x in r[1:]):
        cache[name]={}
        for method,group in plans(w,s,name).items():
            ex=np.zeros(3);elog=np.zeros(3);dist=defaultdict(F)
            for k,a,u in group:
                h,y=run(u);ex+=float(a)*y;elog+=float(a)*np.log(y)
                dist[h]+=a
                path.append([*idx,name,method,k,str(a),h])
            if method=='pre' and name!='MH':
                err=np.max(abs(1e6*np.log(ex/old[*idx,name])))
                errs.append(err)
                assert err<.00001,err
            cache[name][method]=(ex,elog,dict(dist))
            delta=1e6*np.log(ex/cache[name]['pre'][0])
            mid.append([*idx,name,method,*ex,*delta,*(1e6*(np.log(ex)-elog))])
    for case,a,b in tests:
        pre=np.log(cache[a]['pre'][0]/cache[b]['pre'][0])*1e6
        for method in cache[a]:
            if method=='pre' or method not in cache[b]:continue
            xa,la,da=cache[a][method];xb,lb,db=cache[b][method]
            eq=(da==db)
            if case.startswith('blind') and method!='two':assert eq
            post=np.log(xa/xb)*1e6 if not eq else np.zeros(3)
            ldiff=(la-lb)*1e6 if not eq else np.zeros(3)
            scores.append([*idx,method,case,*pre,*post,*(post-pre),*ldiff,int(eq)])
    return hist,path,mid,scores,eventlog,max(errs)
def write(k,head,data):
    f=(D/('mix_'+k+'.csv')).open('w',newline='') if k!='events' else io.TextIOWrapper(gzip.GzipFile(filename=str(D/'mix_events.csv.gz'),mode='wb',mtime=0),encoding='utf-8',newline='')
    with f:
        z=csv.writer(f,lineterminator='\n');z.writerow(head.split());z.writerows(data)
def main():
    jobs=[(w,s,t,q)for t,q in [('L',800),('L',1600),('L',3200),('R',1600)] for w,s in itertools.product('AB',[1,-1])]
    sets=[[] for i in range(5)];err=[]
    with ProcessPoolExecutor(2)as pool:
        for x,y in zip(jobs,pool.map(one,jobs)):
            print(x,len(y[0]),y[-1],flush=True)
            for part,more in zip(sets,y):part.extend(more)
            err.append(y[-1])
    prefix='word sign table q '
    write('runs','run '+prefix+'dose D5 Yp Li10 Neff Tstart_keV',sets[0])
    write('plans',prefix+'name method branch probability run',sets[1])
    write('means',prefix+'name method D5 Yp Li10 bias_D bias_Y bias_Li mean_log_gap_D mean_log_gap_Y mean_log_gap_Li',sets[2])
    write('summary',prefix+'method case pre_D pre_Y pre_Li post_D post_Y post_Li delta_D delta_Y delta_Li mean_log_D mean_log_Y mean_log_Li same_distribution',sets[3])
    write('events','run age_s fraction T_keV',sets[4])
    z={(w,s,t,q,m,c):np.array(rest[:9]) for w,s,t,q,m,c,*rest in sets[3]}
    rows=[]
    for (w,s,t,q,m,c),hi in z.items():
        if q==3200:
            med=z[w,s,'L',1600,m,c];low=z[w,s,'L',800,m,c];r=z[w,s,'R',1600,m,c]
            rows.append([w,s,m,c,*abs(hi[-3:]-med[-3:]),*abs(med[-3:]-low[-3:]),*(r[-3:]-med[-3:])])
    write('precision','word sign method case hi_med_D hi_med_Y hi_med_Li med_lo_D med_lo_Y med_lo_Li R_L_D R_L_Y R_L_Li',rows)
    info=dict(runs=len(sets[0]),max_original_ppm=max(err),grid_max=np.max(np.array([r[4:10]for r in rows]),axis=0).tolist())
    print(info)
    (D/'mix_checks.json').write_text(json.dumps(info,indent=1)+'\n')
if __name__=='__main__':main()
