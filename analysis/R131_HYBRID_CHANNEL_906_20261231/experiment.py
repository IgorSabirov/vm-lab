"""Reconstruct Trace, compare unmodified Layers, and expose separate detector channels."""
import itertools, csv, json, math, sys
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
import numpy as np
from detector import observe, compose
import coupling as c
import engine as e

root=Path(__file__).resolve().parent
result=Path(sys.argv[1])
def read(name):
    with open(root/'in'/name,newline='') as f:return list(csv.DictReader(f))
def save(name,head,lines):
    with open(result/name,'w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(lines)
def equal(a,b,tol=1.e-11):
    err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert err<=tol, (err,a,b)
    return err
def stage4():
    bd=read('stage4_bounds.csv'); seq=bd[1:]
    assert len(seq)==8 and all((r['dataset'],r['condition'],r['pair'])==('D12','primary','memory') for r in seq)
    grid=read('stage4_grid.csv')
    assert all((r['A'],r['B'])==('237','252') and abs(float(r['logBA'])-(float(r['logB0'])-float(r['logA0'])))<1e-11 for r in grid)
    short=[r for r in grid if int(r['n'])==256 and r['mode']=='joint']
    direct=read('stage4_direct.csv')
    assert len(direct)==32 and all(float(r['mean'])*float(r['pooled'])<0 for r in direct)
    return dict(max_memory_primary_D12=max(float(r['power_upper']) for r in seq),
                max_across_parent_grid=float(bd[0]['power_upper']), opposite_in_other_mixtures=len(direct),
                memory_joint_logBA_0573={r['table']:float(r['logBA']) for r in short})
def ctl(w,s,markers,energy):
    er=0.
    for m in (12,13,14,15):
        x=[float(c.prob(w,i,s,m&3,'main',24)) for i in range(24)]
        profile=compose(w,s,energy,x,markers)
        for method,old in [('raw','main'),('equal','equal'),('common','common')]:
            t,b,total=c.series(w,s,m,old,24)
            scale,buf=profile.normalize(method)
            equal(profile.t,t)
            equal(scale*profile.total,float(total))
            er=max(er,equal(buf,b))
    return er

@lru_cache(maxsize=None)
def solve(t,b,q,table):
    return e.solve('A',w=.02230,F=1.,lam=1.,q=q,table=table,
                   law=(np.array(t),np.array(b)),birth=c.begin)

def main():
    obs={}
    for r in read('micro.csv'):
        key=(r['word'],int(r['sign']),r['lower'],int(r['v']),int(r['cut']))
        obs[key]=[[float(r[f'{j}_{k}']) for k in ('p','S','merges','N')] for j in range(9)]
    assert len(obs)==480
    labels={r['label']:int(r['id']) for r in read('labels.csv')}
    history=defaultdict(list)
    for r in read('history.csv'):
        assert float(r['birth'])==c.begin
        history[int(r['id'])].append([float(r['time']),float(r['units'])])
    cuts={(r['word'],int(r['sign']),r['target'],r['ref'],int(r['cut'])):r for r in read('cuts.csv')}
    refY={(int(r['id']),int(r['q'])):[float(r[x]) for x in ('D5','Yp','Li10','Neff')] for r in read('yields.csv')}
    errors=defaultdict(float)
    ledgers=[];phase=[];contrast=[];outputs=[];dose=[];rank=[]
    modes=['raw','anchor328','equal','common']
    methods=[(1600,'L'),(3200,'L'),(3200,'R')]
    for w,s in itertools.product('AB',(1,-1)):
        max_ports=min(c.WORDS[w].count(x) for x in '12')
        assert max_ports==12
        marks=[[c.markers[c.motif(w,i),h] for h in range(8)] for i in range(24)]
        eng=[c.E[w,s,i] for i in range(24)]
        errors['old_layers_b']=max(errors['old_layers_b'],ctl(w,s,marks,eng))
        T=sorted({t for z in marks for t in z if t is not None})
        A=np.array([[z.count(t)*(eng[(i+s)%24]-eng[i]) for i,z in enumerate(marks)] for t in T])
        rank.append((w,s,len(T),np.linalg.matrix_rank(A),sum(t is None for z in marks for t in z)))
        for control,ch in itertools.product(('fixed','matched'),('trigger','drive')):
            y={};sources={};laws={}
            for low in ('328','B20'):
                key=(w,s,low,control,ch)
                ref=('000',0) if control=='fixed' else (low,24)
                x=[observe(obs[w,s,low,59,i],obs[w,s,*ref,i],s,max_ports,ch) for i in range(24)]
                src=compose(w,s,eng,x,marks);sources[low]=src
                hist_id=labels[w+('+' if s==1 else '-')+'_'+low+'_'+control] if ch=='trigger' else ''
                if ch=='trigger':
                    errors['trace_u']=max(errors['trace_u'],equal(np.column_stack([src.t,src.u]),history[hist_id]))
                for v in src.release:
                    if ch=='trigger':
                        c0=cuts[w,s,low,control,v.cut]
                        assert int(c0['E'])==v.E and int(c0['dE'])==v.E_next-v.E
                        errors['trace_p']=max(errors['trace_p'],equal(float(c0['p']),v.x))
                    phase.append((*key,hist_id,v.cut,v.E,v.E_next,v.x,v.n,v.per_marker,v.n*v.per_marker))
                for mode in modes:
                    scale,b=src.normalize(mode,sources['328'].total)
                    laws[low,mode]=np.array(b)
                    expected={'raw':src.total,'equal':{'A':608.,'B':640.}[w],'common':608.,'anchor328':sources['328'].total}[mode]
                    equal(4608*math.fsum(b),expected)
                    dose.append((*key,hist_id,mode,src.total,scale,expected,math.fsum(b),c.begin,np.dot(src.t,b)/math.fsum(b)))
                    ledgers.extend((*key,mode,t,u,src.total,v,scale,a) for t,u,v,a in zip(src.t,src.u,src.b_raw,b))
                    for q,table in methods:
                        a=solve(src.t,b,q,table)
                        y[low,mode,q,table]=a
                        if ch=='trigger' and mode=='raw' and table=='L':
                            errors['trace_output']=max(errors['trace_output'],equal(a[:4],refY[hist_id,q],2e-10))
                        assert a[4]<1e-8
                        outputs.append((*key,hist_id,mode,q,table,*a[:5]))
            a,b=sources.values()
            delta=np.array([v.x-u.x for u,v in zip(a.release,b.release)])
            equal(A@delta,np.array(b.u)-np.array(a.u))
            for mode in modes:
                du=laws['B20',mode]-laws['328',mode]
                def ppm(q,table):
                    return 1e6*np.log(y['B20',mode,q,table][:4]/y['328',mode,q,table][:4])
                l=ppm(3200,'L');raw=ppm(1600,'L');r=ppm(3200,'R')
                contrast.append((w,s,control,ch,mode,b.total-a.total,
                    np.count_nonzero(np.abs(delta)>1e-12),np.count_nonzero(abs(du)>1e-14),
                    np.linalg.norm(du,1),*l,raw[0],r[0]))
    save('cuts.csv','word sign target ref channel trace_id cut E_release E_next x n per_marker contribution',phase)
    save('ledger.csv','word sign target ref channel mode time u_raw total_raw b_raw factor b',ledgers)
    save('profiles.csv','word sign target ref channel trace_id mode total_raw factor total b_total birth mean_time',dose)
    save('yields.csv','word sign target ref channel trace_id mode q table D5 Yp Li10 Neff masserr',outputs)
    save('contrast.csv','word sign ref channel mode delta_total_raw x_changed times_changed L1_b D5 Yp Li10 Neff D5_L1600 D5_R3200',contrast)
    save('rank.csv','word sign times rank empty',rank)
    info=dict(max_errors=dict(errors),stage4=stage4(),solves=solve.cache_info().misses,ledger_rows=len(ledgers),base_series=4*4*3,
              max_mass=max(a[-1] for a in outputs),max_grid_D5=max(abs(a[-2]-a[-6]) for a in contrast))
    print(json.dumps(info,indent=2))
    (result/'summary.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':main()
