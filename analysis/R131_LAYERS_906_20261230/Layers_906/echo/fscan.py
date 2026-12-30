"""R131 scan at fixed baryon density and mechanical period. Run from base."""
import sys,os
sys.path.insert(0,os.getcwd())
from coupling import series, begin, ref, name, markers, E, motif, prob
import engine as en
from itertools import product
from fractions import Fraction
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from collections import defaultdict
import numpy as np
import csv,json

OUT=Path('../results')
OUT.mkdir(exist_ok=True)
sgns=(1,-1)
grids=(800,1600,3200)
tables=('L','R')
omega=.02230
Fs=[0.]+[2.**i for i in range(-7,2)]
mu=385/608
labels=['D','Y','Li']
B=(1,2,4,8)
pairs=[3,5,6,9,10,12]
def write(file,header,rows):
    with open(OUT/('fscan_'+file+'.csv'),'w',newline='') as h:
        w=csv.writer(h)
        w.writerow(header.split())
        w.writerows(rows)
T=np.unique(np.r_[begin,ref,*[series('A',s,m)[0] for s,m in product(sgns,range(16))]])
assert T[0]==begin
def build(s,m):
    t,b,tot=series('A',s,m)
    z=defaultdict(Fraction)
    for i in range(24):
        switch=prob('A',i,s,m&3,'main',24)
        n=E['A',s,i]+switch*(E['A',s,(i+s)%24]-E['A',s,i])
        for j in range(8):
            u=markers[motif('A',i),j] if m&4 else ref
            if u is not None:z[u]+=n
    assert sum(z.values())==tot and sorted(z)==list(t)
    assert all(float(z[x]/4608)==y for x,y in zip(t,b))
    h=np.zeros_like(T)
    h[np.searchsorted(T,t)]=b
    return h,tot
raw={(s,m):build(s,m)for s,m in product(sgns,range(16))}
def run(job):
    s,tab,q,F=job
    Y=[];runs=[]
    for m in [*range(16),16,24]:
        X,tot=raw[s,m&15]
        if m>=16:
            assert tot==608
            X=X*mu
            tot=Fraction(385)
        birth=begin if m&8 else 0.
        y,k=en.solve('A',law=(T,X),birth=birth,details=True,w=omega,F=F,lam=1.,q=q,table=tab)
        assert abs(F*float(tot)/4608.-(X*F).sum())<2.e-16
        assert y[9]<1e-10 and y[10]<3e-13
        Y.append(y[:3])
        runs.append([*job,m,name(m&15)+('_dose' if m>=16 else ''),str(tot),np.count_nonzero(X),F*float(tot)/4608,*y[:5],y[9],y[10]])
    return job,np.array(Y),runs

def transform(A):
    # Independent inclusion-exclusion and forward reconstruction.
    values=np.zeros((20,3))
    for m in range(1,16):
        values[m]=sum((-1)**((m^i).bit_count())*A[i]for i in range(16) if (m&i)==i)
    values[16]=(A[17]-A[16])-values[8]
    values[17]=values[12]-values[16]
    values[18]=A[15]
    values[19]=sum(values[i]for i in range(1,16) if i.bit_count()>1)
    rec=np.stack([sum(values[i]for i in range(16) if (m&i)==i)for m in range(16)])
    return values,float(np.max(abs(rec-A[:16])))
def tag(i):
    return name(i) if i<16 else ('MH_dose','MH_time','total','all_mixed')[i-16]
def exponent(x,y):
    return None if x*y<=0 else np.log2(abs(y/x))
def ratio(x,y):
    return x/y if y!=0 else None
def runscan():
    jobs=list(product(sgns,tables,grids,Fs))
    runs=[];terms=[];d={};merr=0.
    with ProcessPoolExecutor(int(os.environ.get('FSCAN_WORKERS','3'))) as pool:
        for job,Y,r in pool.map(run,jobs):
            runs.extend(r)
            for sc,A in [('log',1e6*np.log(Y/Y[0])),('linear',1e6*(Y/Y[0]-1))]:
                p,err=transform(A)
                merr=max(merr,err)
                d[(*job,sc)]=p
                terms.extend([*job,sc,i,tag(i),*p[i]]for i in range(1,20))
    write('runs','sign table q F mask label weight_units n_nonzero_at_unit dose D5 Yp Li10 Neff mass_error jump shoot',runs)
    write('terms','sign table q F scale mask label D Y Li',terms)
    return d,merr
if __name__=='__main__':
    d,merr=runscan()
    print('generated',len(d),'sets, maximum closure',merr,flush=True)

def process(d,merr):
    with (OUT/'fscan_runs.csv').open()as f: runs=list(csv.DictReader(f))
    totals=dict(runs=len(runs),masks=sum(int(r['mask'])<16 for r in runs),base_age_nodes=len(T),fgrid=Fs,closure=merr)
    ratios=[];lim=[];dominance=[];slopes=[];zeros=[];z0=[];control=[];num=[];summary=[]
    old=[r for r in en.read('out/terms.csv') if r['case']=='main'and r['type']=='interaction'and r['word']=='A']
    assert len(old)==2*2*3*15
    for s,tab,sc in product(sgns,tables,('log','linear')):
        def val(q,f):
            return d[s,tab,q,f,sc]
        def lead(q,n=0):
            x,y,z=Fs[1+n:4+n]
            return (8*val(q,x)/x-6*val(q,y)/y+val(q,z)/z)/3.
        for q in grids:
            L=lead(q);L2=lead(q,1)
            zeros.append(float(np.max(abs(val(q,0.)))))
            for i,c in enumerate(labels):
                for m in range(1,20):
                    l=L[m,i];d1=L2[m,i]-l
                    d2=lead(1600)[m,i]-l if q==3200 else ''
                    y=val(q,1.)[m,i];y2=val(q,2.)[m,i]
                    lim.append([s,tab,q,sc,c,tag(m),l,d1,d2,y,y-l,y2-2*l])
                if q==3200 and sc=='log':
                    pred=(mu-1)*L[8,i]
                    z0.append([s,tab,c,L[8,i],L[12,i],L[16,i],pred,L[16,i]-pred,L[17,i],L[16,i]/L[12,i],L[17,i]/L[12,i]])
            for f in Fs:
                a=val(q,f)
                for i,c in enumerate(labels):
                    for m in pairs:
                        u=m&-m;v=m^u
                        x,y,t=a[u,i],a[v,i],a[m,i]
                        ratios.append([s,tab,q,f,sc,c,tag(m),x,y,t,ratio(t,x) if f else None,ratio(t,y) if f else None])
                    if not f: continue
                    u=sorted(pairs,key=lambda m:-abs(a[m,i]))
                    dominance.append([s,tab,q,f,sc,c,tag(u[0]),tag(u[1]),abs(a[u[0],i]/a[u[1],i]),a[12,i],a[16,i],a[17,i]])
                    if q==3200:
                        for m in [*B,*pairs,16,17]:
                            y=a[m,i]; med=val(1600,f)[m,i];low=val(800,f)[m,i]
                            num.append([s,tab,f,sc,c,tag(m),y,med-low,y-med,np.sign(y)==np.sign(med)==np.sign(low)])
                        if sc=='log':
                            summary.append([s,tab,f,c,*a[[1,2,4,8,12],i],a[12,i]/a[4,i],a[12,i]/a[8,i],a[16,i],a[17,i],a[18,i],a[19,i]])
                    if f<2:
                        b=val(q,2*f)
                        for m in [*B,*pairs,16,17,18,19]:
                            y=a[m,i];z=b[m,i];p=exponent(y,z)
                            u=m&-m;v=m^u
                            def diff(n):
                                if m not in pairs or p is None:return None
                                k=exponent(a[n,i],b[n,i])
                                return p-k if k is not None else None
                            slopes.append([s,tab,q,f,2*f,sc,c,tag(m),y,z,p,diff(u),diff(v)])
            if sc=='log':
                for r in old:
                    if (int(r['sign']),r['table'],int(r['q']))!=(s,tab,q):continue
                    err=val(q,1.)[int(r['mask'])]-np.array([float(r[c])for c in labels])
                    control.append([s,tab,q,r['label'],*err])
    write('pairs','sign table q F scale channel pair single1 single2 interaction ratio1 ratio2',ratios)
    write('slopes','sign table q F1 F2 scale channel label at_F1 at_F2 power power_ratio1 power_ratio2',slopes)
    write('limit','sign table q scale channel label slope0 shift_double_window med_minus_high at1 excess1 excess2',lim)
    write('mh_origin','sign table channel Hprime MHprime doseprime dose_prediction difference timeprime dose_share time_share',z0)
    write('order','sign table q F scale channel largest second top_to_second MH MH_dose MH_time',dominance)
    write('control','sign table q label D Y Li',control)
    write('precision','sign table F scale channel label q3200 medium_minus_low high_minus_medium sign_same',num)
    write('main','sign table F channel V Q M H MH MH_M MH_H MH_dose MH_time total mixed',summary)
    totals.update(
        zero_max_ppm=max(zeros),
        grid_q1600_3200_max_ppm=max(abs(r[-2]) for r in num if r[3]=='log'),
        original_q3200_max_ppm=max(abs(x)for r in control if r[2]==3200 for x in r[-3:]),
        largest_MH=sum(r[6]=='MH'for r in dominance),order_cases=len(dominance),
        sign_stable_grid=sum(bool(r[-1])for r in num),precision_cases=len(num),
        top_to_second_min=float(min(r[8] for r in dominance)),
        MH_sign_by_channel={c:sorted(set(int(np.sign(r[9]))for r in dominance if r[5]==c))for c in labels},
        sensitivity_F0_MH=max(abs(r[7])for r in lim if r[2]==3200 and r[3]=='log'and r[5]=='MH'),
        dose_slope_max_abs_discrepancy=max(abs(r[7])for r in z0),
        max_jump=max(float(r['jump'])for r in runs),max_mass_err=max(float(r['mass_error'])for r in runs))
    print(totals,flush=True)
    assert totals['zero_max_ppm']<1e-6 and totals['original_q3200_max_ppm']<.05 and merr<1e-6
    (OUT/'fscan_summary.json').write_text(json.dumps(totals,indent=2)+'\n')
if __name__=='__main__':
    process(d,merr)
