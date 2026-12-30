"""Pairs, single histories, sensitivity and closure. All changes in log ppm."""
from core import *
def arr(r):return np.array([float(r[k])for k in CH])
main=read(OUT/'network.csv');g={}
for r in main+read(OUT/'refine.csv'):
    t=r['tag']
    if t=='primary':t='q'+r['q'] if r['q']!='3200' else 'Rada' if r['scheme']=='R' else 'rates_R' if r['table']=='R' else t
    z=g.setdefault(t,{}).setdefault(r['name'],{})
    assert r['stage']not in z
    z[r['stage']]=arr(r)
p=g['primary']
matches=[]
for r in read(ROOT/'rates/results/solver_runs.csv'):
    if (r['solver'],r['table'],r['q'],r['key'])==('Alexander3','L','3200','base'):
        diff=delta(p[r['name']]['linx'],arr(r))
        matches.append(dict(name=r['name'],**vec(diff)))
        assert max(abs(diff))<.0001
wr('baseline',matches)
terms=dict(heat='clock id',density='qonly id',time='time id',mix='clock id time qonly',average='avg clock',flavor='electron avg',shape='spec electron',shape_avg='spec avg',total='spec id',corrected='spec selfid',no_shape='electron id',no_shape_corr='electron selfid',mean_id='avg id',mean_corr='avg selfid',ccr='id selfid',direct='avg fixedavg',direct_spec='spec fixedspec',conditional='alt spec',original='linxavg linx',net='transfer linx',shared='commontransfer linx',adapted='transfer commontransfer',cache='prtab prinst')
def values(z,u,v):
    res={}
    if v not in z or (u and u not in z):return res
    d=z[v]
    for s,x in d.items():
        if u and s in z[u]:res['at_'+s]=delta(x,z[u][s])
    for k,term in terms.items():
        w=term.split()
        if any(s not in d or (u and s not in z[u])for s in w):continue
        def diff(x):return delta(x[w[0]],x[w[1]]) if len(w)==2 else delta(x[w[0]],x[w[2]])-delta(x[w[3]],x[w[1]])
        res[k]=diff(d)-(diff(z[u])if u else 0.)
    if 'total' in res:
        for keys in [['heat','average','flavor','shape'],['density','time','mix','average','flavor','shape']]:
            if all(k in res for k in keys):assert max(abs(res['total']-sum(res[k]for k in keys)))<1e-6
    return res
data=[];checks=[];sweep=[]
for a,b in [('',m)for m in sc]+pairs:
    y=values(p,a,b)
    for k,v in y.items():data.append(dict(src=a,dst=b,part=k,**vec(v)))
    for t,z in g.items():
        if t=='primary':continue
        for k,v in values(z,a,b).items():
            if k in y:checks.append(dict(src=a,dst=b,test=t,part=k,**vec(v-y[k])))
        if not a and b in z:
            for k,v in z[b].items():sweep.append(dict(name=b,test=t,stage=k,**vec(delta(v,p[b][k]))))
wr('changes',data);wr('pair_checks',checks);wr('stage_checks',sweep)
print('Closure passed.',len(data),len(checks),len(sweep))
