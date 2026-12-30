"""All integer ticks weighted exactly by each run's duration."""
from blocks import *
from bisect import bisect_right
import math,io
T=1<<20
forecast=json.loads((R/'forecasts.json').read_text())
pc=zipfile.ZipFile(R/'inputs'/'PairClock_906.zip')
old={(r['word'],int(r['sign']),int(r['t'])):int(r['L']) for r in csv.DictReader(io.StringIO(pc.read('PairClock_906/data/long.csv').decode()))if r['law']=='G'}
def ticks(w,s):
    p,x=I.start(w,s);t=0;data=[(0,len(w))]
    while t<T:
        dt,y,_=I.tick(x,p,s);t+=dt
        if y[0]!=x[0]:
            assert dt==1 and t<=T
            data.append((t,y[0]))
        x=y
    return data
def stats(data,a,b):
    n=b-a+1;sx=(a+b)*n//2
    sumsq=lambda t:t*(t+1)*(2*t+1)//6
    sxx=sumsq(b)-sumsq(a-1);sy=sxy=syy=0
    for (t,u),(t1,v) in zip(data,data[1:]+[(T+1,0)]):
        i=max(t,a);j=min(t1-1,b)
        if i>j:continue
        y=u*u;k=j-i+1
        sy+=y*k;sxy+=y*(i+j)*k//2;syy+=y*y*k
    g=n*sxy-sx*sy;d=n*sxx-sx*sx;e=n*syy-sy*sy
    return (F(g,2*d),F(d*sy-g*sx,n*d),F(g*g,d*e) if e else None)
def read(f):
    with f.open() as h:return list(csv.DictReader(h))
def labelword(label):return forecast[label]['word'] if label in forecast else label
def one(key):
    label,s=key;w=labelword(label);d='forward' if s==1 else 'reverse'
    prefix=root/'direct'/label
    events=ticks(w,s)
    get=lambda t:events[bisect_right(events,(t,10**12))-1][1]
    check=[];fits=[]
    if label in forecast:
        c=json.loads((root/'holdout'/f'{label}_{s}.json').read_text())
        for t0,n in zip(forecast[label]['at'],forecast[label]['u']):
            if t0*s>0:
                assert get(abs(t0))==n
                check.append((label,s,'forecast_u',t0,n,get(abs(t0))))
    else:c=json.loads((root/'cert'/f'{w}_{s}.json').read_text())
    k=F(c['kappa'])
    if (w,s) in known:
        for e in range(21):
            n=old[w,s,2**e]
            assert get(2**e)==n
            check.append((w,s,'PairClock_length',2**e,n,n))
    if (f:=Path(str(prefix)+'_'+d+'.csv')).exists():
        dense=[(int(r['t']),int(r['u']))for r in read(f)]
        assert dense==events
        check.append((label,s,'event_stream',T,len(dense)-1,len(events)-1))
        rows=[r for r in read(Path(str(prefix)+'.csv')) if r['direction']==d and int(r['log2_T'])>=12]
    else:rows=[]
    for e in [12,14,16,18,20]:
        b=2**e
        for name,a in [('all',0),('half',b//2+1),('quarter',b//4+1)]:
            kh,inter,r2=stats(events,a,b)
            if rows:
                row=rows.pop(0)
                assert (name,a,b,get(b))==(row['window'],int(row['first_t']),int(row['last_t']),int(row['u_last']))
                for value,field in [(kh,'slope_half'),(inter,'u2_intercept'),(r2,'R_squared')]:
                    assert math.isclose(float(value),float(row[field]),rel_tol=1e-10,abs_tol=1e-7 if field=='u2_intercept' else 1e-10),(label,s,field,value,row[field])
            fits.append((label,s,name,a,b,get(b),str(k),str(kh),float(kh),float(kh-k),float(inter),float(r2) if r2 is not None else None,math.log2(math.comb(2*get(b),len(c['state'][1])))))
    assert not rows
    return check,fits
if __name__=='__main__':
    labels=list(dict.fromkeys([w for w,s in known]+[plan['primary'],'3000000300000000','length100','odd','even']))
    with ProcessPoolExecutor(4)as pool:
        results=list(pool.map(one,[(l,s) for l in labels for s in [1,-1]]))
    for n,file,cols in [(0,'lengths.csv','label sign test t reference obtained'),(1,'fits.csv','label sign window from through u kappa fit_rational fit error intercept R2 capacity_bits')]:
        with (root/file).open('w')as f:
            out=csv.writer(f);out.writerow(cols.split())
            for a in results:out.writerows(a[n])
