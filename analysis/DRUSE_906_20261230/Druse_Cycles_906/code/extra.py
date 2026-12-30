"""Exploratory checks after the first partial data. No trajectory changes."""
from pathlib import Path
import numpy as np,csv,json
from scipy.spatial import cKDTree
from measure import ROOT,out,components,save
def rows():
    records=[];partial=[];lines=[]
    u=np.array([1.,.2,.1]);u/=np.linalg.norm(u)
    with (out/'main.csv').open() as f:main=list(csv.DictReader(f))
    for r in main:
        tag=r['tag'];g=int(r['g'])
        path=ROOT/'data'/tag/'run.npz'
        with np.load(path) as d:
            x=d['x'];b=d['bx'];v=d['v'];dv=d['dv']
        i,j=cKDTree(x).query_pairs(1.35,output_type='ndarray').T
        ok=lambda y:np.linalg.norm(y[i]-y[j],axis=1)<=1.35
        a=ok(b)
        center=x-x.mean(0);proj=center@u
        thick=np.sqrt((proj@proj)/len(x))
        flat=thick/np.sqrt((np.sum(center*center)/len(x)-thick**2)/2)
        across=proj[i]*proj[j]<0
        p=ROOT/'probes'/tag
        if not (p/'zero.npz').exists():continue
        q={m:np.load(p/(m+'.npz'))['bx'] for m in ['zero','same','cross']}
        ctrl=ok(q['zero']);same=ok(q['same']);cross=ok(q['cross'])
        assert abs(np.mean(a)-float(r['S']))<1e-12
        def js(b):
            return np.sum(a)/(len(i)+len(cKDTree(b).query_pairs(1.35,output_type='ndarray'))-np.sum(a))
        records.append(dict(tag=tag,g=g,weight=float(r['weight']),width=thick,aspect=flat,cutplane=across.mean(),
          S=a.mean(),S0=ctrl.mean(),S0_minus_S=ctrl.mean()-a.mean(),survival_if_stable=a[ctrl].mean(),
          survival_fixed_if_stable=same[ctrl].mean(),survival_cross_if_stable=cross[ctrl].mean(),
          survives_hit_only=(a&~ctrl).mean(),J=js(b)))
        for m,y in [('main',b)]+list(q.items()):
            with np.load(path if m=='main' else p/(m+'.npz')) as d:
                dd=d['dv'];en=d['ener' if m=='main' else 'energy']
                dose=np.sum(dd*(v+.5*dd))/len(x)
                if m!='main':assert abs(dose-dict(same=1.9,cross=.65,zero=0)[m])<1.e-11
                assert np.isfinite(y).all() and np.linalg.norm(dd.sum(0))<1e-8
            c,s=components(y)
            partial.append(dict(tag=tag,g=g,mode=m,dose=dose,dE_N=(en[1]-en[0])/len(x),n=len(x),
               n_big=int(np.sum(s>=40)),biggest=s[0],second=s[1] if len(s)>1 else 0,unseeded=np.sum(s[s<40]),
               max_small=max([0]+list(s[s<40])),short_hops=float(ok(y).mean())))
    if not records:return
    save('paired',records);save('probe_check',partial)
    cols=list(records[0])[3:]
    for g in range(1,5):
        section=[d for d in records if d['g']==g]
        if section:
            w=[d['weight'] for d in section]
            lines.append(dict(g=g,n=len(section),**{k:np.average([d[k]for d in section],weights=w) for k in cols}))
    save('paired_means',lines)
    print('control',len(records),'x 4, max drift',max(abs(r['dE_N'])for r in partial))
    print(json.dumps(lines,indent=1))
if __name__=='__main__':rows()
