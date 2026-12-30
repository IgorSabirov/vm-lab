"""Exact full-ring detector, longer observation window, unchanged physical clocks."""
import os,sys
sys.path[:0]=[os.getcwd(),'..']
import itertools,csv,json,time
from pathlib import Path
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
import color24 as a, prep
from law import norm,E,O
import coupling as c,engine as e
import numpy as np
D=Path('../../results/')
def save(k,cols,rows):
    with (D/('extend_'+k+'.csv')).open('w',newline='') as f:
        wr=csv.writer(f,lineterminator='\n');wr.writerow(cols.split());wr.writerows(rows)
def calc(job):
    w,s,i=job
    L=a.Named(a.WORDS[w],i)
    psi={L.init:E};hist={L.init:1};base=1;rows=[]
    simple=L.init;st={}
    if w=='B' and s<0:
        names,b=L.init
        def init(t):return names,b[:i]+bytes([(b[i]&48)|prep.mask(b[i]&15,t)])+b[i+1:]
        st={init(2):(E,O,1),init(3):(O,E,1)}
    for n in range(1,13+int(s<0)):
        simple=next(L.edges24(simple,'S',s))[0]
        psi,hist=a.step(L,psi,hist,'minus',s);base*=a.DEN**2
        assert sum(norm(v)for v in psi.values())==sum(hist.values())==base
        if st:st=prep.advance(st,lambda z:L.edges24(z,'minus',s),n==1)
        j=n-int(s<0)
        if j==0:continue
        t=int(a.flags(simple[1])[2]>0)
        x=y=0
        for z,h in hist.items():
            if a.flags(z[1])[2]:
                x+=norm(psi.get(z,O));y+=h
        p,ph=F(x,base),F(y,base)
        u,v=prep.measure(st,base,lambda z:a.flags(z[1])[2]>0)[:2] if st else ('','')
        rows.append([w,s,i,j,t,p,ph,u,v,len(psi),len(hist),len(st)])
    return rows
def samples():
    jobs=[(w,s,i)for s in (-1,1)for i in range(24)for w in 'AB']
    with ProcessPoolExecutor(2) as pool:
        out=[]
        for job,rows in zip(jobs,pool.map(calc,jobs)):
            print(*job,*rows[-1][-3:],flush=True);out+=rows
    save('probes','word sign cut j S VQ real_deph pi2 minus_pi2 coherent_states path_states pair_states',out)

def network():
    old={(r['word'],int(r['sign']),r['case'],int(r['q'])):np.array([float(r[k])for k in ('D5','Yp','Li10')]) for r in e.read('../results/bridge_runs.csv')if r['table']=='L'}
    obs={(r['word'],int(r['sign']),int(r['cut']),int(r['j'])):r for r in e.read(D/'extend_probes.csv')}
    pair={(r['word'],int(r['sign']),int(r['cut']),int(r['j'])):r for r in e.read('../results/prep24.csv')if r['law']=='minus'}
    ref=c.full();info=[];cuts=[];runs=[];events=[];errs=[];cache={};witness=[]
    for (w,s,i,j),p in obs.items():
        if j<=8:
            assert F(p['S'])==ref[w,i,s,'S',j][0]
            assert (F(p['VQ']),F(p['real_deph']))==ref[w,i,s,'minus',j]
            if p['pi2']:assert all(F(p[k])==F(pair[w,s,i,j][k])for k in ('pi2','minus_pi2'))
    for w,s in itertools.product('AB',[1,-1]):
        cases=[('color','real_minus','MH'),('deph','real_minus','real_deph')]
        if w=='B' and s<0:cases.append(('conj','i_minus','i_conj'))
        ages=sorted(set(t for i in range(24)for h in range(8)if (t:=c.markers[c.motif(w,i),h])is not None))
        for n in range(8,13):
            data={};signals={};hist={}
            for tag in dict.fromkeys(k for r in cases for k in r[1:]):
                name=dict(real_minus='VQ',real_deph='real_deph',i_minus='pi2',i_conj='minus_pi2',MH='S')[tag]
                z={t:F(0)for t in ages};raw=[];m=[];energy=[]
                for i in range(24):
                    y=[obs[w,s,i,j]for j in range(1,n+1)]
                    r=[abs(F(row[name])-int(row['S']))for row in y]
                    p=sum(r)/n
                    a,b=c.E[w,s,i],c.E[w,s,(i+s)%24]
                    v=a+(b-a)*p
                    raw+=r;m.append(p);energy.append(v)
                    all_t=[c.markers[c.motif(w,i),h]for h in range(8)]
                    for t in all_t:
                        if t is not None:z[t]+=v
                    cuts.append([w,s,n,tag,i,p,a,b,v,sum(t is not None for t in all_t)])
                signals[tag]=[raw,m,energy];hist[tag]=tuple(z.values())
                for q in (1600,3200):
                    key=(w,s,q,hist[tag])
                    if key not in cache:
                        weights=np.array([float(h/4608)for h in hist[tag]])
                        res,kt=e.solve(w,w=.02230,F=1.,lam=1.,q=q,table='L',law=(np.array(ages),weights),birth=c.begin,details=True)
                        assert res[4]<1e-8 and res[9]<1e-10 and res[10]<3e-13
                        run='E'+str(len(cache))
                        for t,v,b in zip(ages,hist[tag],kt):events.append([run,t,v,v/4608,b])
                        cache[key]=run,res
                    run,res=cache[key];data[tag,q]=res[:3]
                    runs.append([w,s,n,tag,q,run,sum(hist[tag]),*res[:4]])
                    if n==8 and tag!='MH':
                        err=np.max(abs(np.log(res[:3]/old[w,s,tag,q])*1e6));errs.append(err)
                        assert err<.000001,err
            for case,k1,k0 in cases:
                counts=[sum(x!=y for x,y in zip(u,v)) for u,v in zip(signals[k1],signals[k0])]
                if n==12:
                    for index,(x,y) in enumerate(zip(signals[k1][0],signals[k0][0])):
                        if x==y:continue
                        i=index//n
                        a,b=c.E[w,s,i],c.E[w,s,(i+s)%24]
                        witness.append([w,s,case,i,index%n+1,x,y,x-y,a,b,(x-y)*(b-a)])
                zz=[x-y for x,y in zip(hist[k1],hist[k0])]
                contrasts=[1e6*np.log(data[k1,q]/data[k0,q])for q in (3200,1600)]
                info.append([w,s,n,case,24*n,*counts,sum(bool(x)for x in zz),sum(zz),float(sum(zz)),*contrasts[0],*abs(contrasts[0]-contrasts[1])])
    save('changes','word sign case cut j shift_left shift_right d_shift E E_neighbor d_E',witness)
    save('summary','word sign n case probes changed_probes changed_means changed_E changed_times delta_units_exact delta_units D Y Li grid_D grid_Y grid_Li',info)
    save('cuts','word sign n name cut mean_shift E E_neighbor E_read count_markers',cuts)
    save('runs','word sign n name q run units D5 Yp Li10 Neff',runs)
    save('events','run age_s units fraction T_keV',events)
    check=dict(unique_runs=len(cache),check8_max=max(errs),grid_max=np.max([r[-3:]for r in info],axis=0).tolist())
    (D/'extend_checks.json').write_text(json.dumps(check,indent=1)+'\n')
    print(check)
if __name__=='__main__':
    samples();network()
