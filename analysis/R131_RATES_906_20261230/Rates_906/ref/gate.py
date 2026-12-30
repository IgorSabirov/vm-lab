"""Order of the energetic factor and mechanical selection. From echo/base, python -B ../../gate.py."""
from pathlib import Path
import os,sys,csv,json,itertools,shutil,tempfile
for v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
sys.path.insert(0,os.getcwd())
from fractions import Fraction as Fr
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import numpy as np
import coupling as c
import engine as en
OUT=Path('../../results')
OUT.mkdir(exist_ok=True)
FF=(0.,.25,.5,1.,2.)
HH=(.025,.0125,.00625)
CPUS=int(os.environ.get('GATE_WORKERS','2'))
def dump(n,data):
    with (OUT/('gate_'+n+'.csv')).open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=tuple(data[0]),lineterminator='\n');w.writeheader();w.writerows(data)
def trace(job):
    f,h,j,w=job
    tr=run.Track(h)
    P=tr.period
    start=((j/8-run.PH)%1)*P
    for k,m in enumerate(w):
        tr.until(start+k*P)
        dv=f*(-.01 if m=='1'else .01)
        run.kick(tr.y,dv)
        tr.until(start+(k+run.WIDTH)*P)
        run.kick(tr.y,-dv)
    end=tr.t+run.TAIL*P
    _,_,ev=run.evolve(tr.y,tr.signs,run.TAIL*P,tr.h)
    traces=[np.r_[tr.events[k],tr.t+ev[t]]for k,t in enumerate((0,2))]
    ts=end+np.arange(-26,-2,.5)*P
    vals=np.array([run.lag_at(t,traces) for t in ts])
    loss=int(np.rint(np.median(vals)))
    err=float(np.max(np.abs(vals-loss)))
    a,b=traces
    stop=min(a[-1],b[-1])
    points=np.unique(np.r_[0.,a[(a>0)&(a<=stop)],b[(b>0)&(b<=stop)]])
    lags=np.interp(points,b,np.arange(len(b)))-np.interp(points,a,np.arange(len(a)))
    assert not np.any(lags%1==.5)
    tags=np.rint(lags).astype(int)
    assert tags[0]==0
    jumps=np.diff(tags)
    assert np.max(abs(jumps))<=1
    events=[]
    for i in np.flatnonzero(jumps):
        target=tags[i]+.5*jumps[i]
        x=points[i]+(target-lags[i])*(points[i+1]-points[i])/(lags[i+1]-lags[i])
        avail=max(z[np.searchsorted(z,x,side='right')] for z in traces)
        events.append((int(tags[i]),int(tags[i+1]),x/P,avail/P))
    times=[x[2:] for x in events if x[:2]==(0,1)]
    t,u=times[0] if times and loss==1 else (None,None)
    return dict(Fkick=f,h=h,phase=j,motif=w,P=P,loss=loss,settled_error=err,lag_min=min(lags),lag_max=max(lags),changes=len(events),negative=sum(jumps<0),forward=sum(jumps>0),first_W_P=t,recordable_P=u,events=json.dumps(events,separators=(',',':')))
def mechanical():
    global run
    with tempfile.TemporaryDirectory()as tmp:
        src=Path(tmp)/'mechanics'
        shutil.copytree('mechanics',src)
        sys.path.insert(0,str(src))
        from first_winding import run as donor
        run=donor
        jobs=itertools.product(FF,HH,range(8),run.INPUTS)
        with ProcessPoolExecutor(CPUS,mp_context=get_context("fork"))as pool:
            data=[]
            for r in pool.map(trace,jobs,chunksize=4):
                data.append(r)
                if len(data)%128==0:
                    b=data[-128:]
                    print('Fkick,h',r['Fkick'],r['h'],'lost',sum(x['loss']==1 for x in b),'other',sum(x['loss'] not in (0,1) or x['changes']!=x['loss'] for x in b),'maxerr',max(x['settled_error']for x in b),'t_min',min((x['recordable_P']for x in b if x['recordable_P']),default=None),flush=True)
        dump('markers',data)
        preparation()
        sensitive()
    return data
names=['D5','Yp','Li10','Neff','mass_err','Tmax_keV','Tmin_keV','direct_Li10','Be10','energy_jump','shooting_error','Tstart_keV','final_store_plus_cold']
def execute(key):
    tab,q,h,s,m,k,e,bb=key
    t,b,total,count=series[h,k,s,m]
    if e:
        y,kt=en.solve('A',w=.02230,F=e,lam=1.,q=q,table=tab,law=(t,b),birth=bb,details=True)
        return y,kt
    return en.solve('0',w=.02230,q=q,table=tab,details=True)[0],[]
def network():
    global series
    series={}
    arr=list(csv.DictReader((OUT/'gate_markers.csv').open()))
    lookup={(float(r['h']),float(r['Fkick']),r['motif'],int(r['phase'])):r for r in arr}
    assert len(lookup)==1920
    assert all(int(r['loss']) in (0,1) and int(r['changes'])==int(r['loss']) and int(r['negative'])==0 for r in arr)
    donor=list(en.read('data/markers.csv'))
    for r in donor:
        z=lookup[HH[-1],1,r['letters'],int(r['j'])]
        for a,b in zip(['loss','period','changes','first_W_P','recordable_P','lagmax'],['loss','P','changes','first_W_P','recordable_P','lag_max']):
            assert r[a]==z[b] or float(r[a])==float(z[b]),(a,r[a],z[b])
    cuts=[];beg={};com={};checks=0
    for h,k in itertools.product(HH,FF):
        beg[h,k]=min(float(r['recordable_P']) for (a,b,u,v),r in lookup.items() if a==h and b==k and r['recordable_P'])
    for h in HH:com[h]=min(beg[h,k]for k in FF)
    for s,m in itertools.product([1,-1],[4,12,15]):
        ps=[]
        for i in range(24):
            p=c.prob('A',i,s,m&3,'main',24)
            a,b=c.E['A',s,i],c.E['A',s,(i+s)%24]
            n=a+p*(b-a);w=c.motif('A',i)
            ps.append((w,n))
            cuts.append(dict(sign=s,mask=c.name(m),i=i,motif=w,p=str(p),E=a,E_next=b,n=str(n)))
        for h,k in itertools.product(HH,FF):
            z=defaultdict(Fr);count=0
            for w,n in ps:
                for j in range(8):
                    t=lookup[h,k,w,j]['recordable_P']
                    if k==1:
                        for f in FF:
                            assert Fr(f)*(n if t else 0)==(Fr(f)*n if t else 0)
                            checks+=1
                    if t:
                        z[float(t)]+=n;count+=1
            t=np.array(sorted(z),float)
            b=np.array([float(z[x]/4608)for x in t])
            total=sum(z.values())
            if k==1 and h==HH[-1]:
                t0,b0,total0=c.series('A',s,m)
                assert np.array_equal(t0,t) and np.array_equal(b0,b) and total0==total
            series[h,k,s,m]=t,b,total,count
    dump('cuts',cuts)
    queue={}
    for tab,q,h in ([(tab,q,HH[-1]) for tab in 'LR' for q in (800,1600,3200)]+[('L',1600,h) for h in HH[:-1]]):
        for s,m,f in itertools.product([1,-1],[4,12,15],FF):
            for mode,k,e in [('after',1.,f),('kick',f,1.),('both',f,f),('kick_fix',f,1.)]:
                if mode=='kick_fix' and m==4: continue
                bb=(com[h] if mode=='kick_fix' else beg[h,k]) if m&8 else 0.
                queue[tab,q,h,s,m,f,mode]=(tab,q,h,s,m,k,e,bb) if e else (tab,q,h,1,4,1.,0.,0.)
    jobs=list(dict.fromkeys(queue.values()))
    print('network',len(jobs),flush=True)
    with ProcessPoolExecutor(CPUS,mp_context=get_context("fork"))as pool:
        reg=dict(zip(jobs,pool.map(execute,jobs,chunksize=3)))
    out=[];events=[]
    for case,key in queue.items():
        tab,q,h,s,m,f,mode=case
        k,e=(1.,f) if mode=='after' else (f,f if mode=='both' else 1.)
        t,b,total,count=series[h,k,s,m]
        y,kt=reg[key]
        b0=reg[queue[tab,q,h,s,m,0.,'after']][0]
        az=reg[queue[tab,q,h,s,m,f,'after']][0]
        if f==1. and mode in ('kick','both'): assert np.array_equal(az,y)
        row=dict(table=tab,q=q,h=h,sign=s,mask=c.name(m),F=f,mode=mode,Fkick=k,Fenergy=e,registered=count,raw=str(total),amplitude=e*float(total/4608),birth_s=key[-1] if e else '',tmin_s=min(t) if e else '',tmax_s=max(t) if e else '')
        for j,x in enumerate(y):row[names[j]]=x if e or j not in [5,6] else ''
        for tag,ref in [('vs_zero',b0),('vs_after',az)]:
            for j,z in enumerate(1e6*np.log(y[:3]/ref[:3])):row[tag+'_'+names[j]]=z
        out.append(row)
        if e and h==HH[-1] and q==3200:
            for i,(ti,u,ki) in enumerate(zip(t,b,kt)):events.append(dict(table=tab,q=q,h=h,sign=s,mask=c.name(m),F=f,mode=mode,event=i,t_s=ti,weight=e*u,T_keV=ki))
    dump('bbn',out);dump('events',events)
    print('commutation checks',checks,'scenarios',len(out),flush=True)
def preparation():
    initial=run.DELAY
    rows=[]
    try:
        for d in (initial,0.):
            run.DELAY=d
            for h in HH:
                rows.append(dict(delay=d,**trace((0.,h,0,''))))
    finally:run.DELAY=initial
    dump('preparation',rows)
def sensitive():
    '''Post hoc refinement, late confirmations whose last two time estimates differ by over 0.0001 P.'''
    global run
    arr=list(csv.DictReader((OUT/'gate_markers.csv').open()))
    at={(float(r['h']),float(r['Fkick']),int(r['phase']),r['motif']):float(r['recordable_P']) for r in arr if r['recordable_P']}
    jobs=[(k,.003125,j,w)for h,k,j,w in at if h==.00625 and abs(at[h,k,j,w]-at[.0125,k,j,w])>.0001]
    with ProcessPoolExecutor(CPUS,mp_context=get_context("fork"))as pool:data=list(pool.map(trace,jobs))
    dump('refined',data)
def summarize():
    import pandas as pd
    def read(n):return pd.read_csv(OUT/('gate_'+n+'.csv'),float_precision='round_trip')
    d=read('markers')
    ar=read('bbn')
    ref=read('refined')
    a=d.query('h==.00625').pivot(index=['motif','phase'],columns='Fkick',values='loss')
    tm=d.pivot(index=['motif','phase','Fkick'],columns='h',values='recordable_P')
    ls=d.pivot(index=['motif','phase','Fkick'],columns='h',values='loss')
    tr=ref.set_index(['motif','phase','Fkick']).recordable_P
    assert (ls.nunique(axis=1)==1).all() and (ref.loss==1).all() and (ref.changes==1).all()
    y=dict(mechanical_rows=len(d),checks_exact=17280,bbn_rows=len(ar),max_settled_lag_error=float(d.settled_error.max()),
           flags_different_between_h=int((ls.nunique(axis=1)!=1).sum()),registered_at_fine=a.sum().tolist(),
           opened_since_previous_F=(a.diff(axis=1)>0).sum().tolist(),closed_since_previous_F=(a.diff(axis=1)<0).sum().tolist(),
           max_delta_recordable_P=tm.diff(axis=1).abs().max().dropna().to_dict(),
           count_targeted_refinement=len(ref),max_delta_targeted_recordable_P=float((tm[.00625]-tr).abs().max()),
           channel_order=['D5','Yp','Li10'],max_absolute_diagnostic=ar[['mass_err','energy_jump','shooting_error']].abs().max().to_dict())
    for kind in ('vs_after','vs_zero'):
        A=ar.set_index(['h','q','table','mask','F','mode','sign'])[[kind+'_'+k for k in y['channel_order']]].sort_index()
        for t in 'LR':
            for q in (800,1600):
                y[f'{kind}_max_q{q}_to_{2*q}_{t}']=(A.loc[.00625,q,t]-A.loc[.00625,q*2,t]).abs().max().tolist()
        for h in (.025,.0125):
            y[f'{kind}_max_h{h}_to_{h/2}_L']=(A.loc[h,1600,'L']-A.loc[h/2,1600,'L']).abs().max().tolist()
        y[f'{kind}_max_L_to_R']=(A.loc[.00625,3200,'L']-A.loc[.00625,3200,'R']).abs().max().tolist()
    (OUT/'gate_checks.json').write_text(json.dumps(y,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    mechanical()
    network()
    summarize()
