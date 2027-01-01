"""Read reruns, compare with source, evaluate continuum of phase preparations."""
from pathlib import Path
import csv,math,sys,json
import numpy as np
dst=Path(sys.argv[1])
def parse(f):
    with open(f) as h:rows=list(csv.DictReader(h))
    d={(float(x['t']),x['label']):{k:float(v)for k,v in x.items()if k!='label'}for x in rows}
    assert len(d)==len(rows)
    return d
def save(n,rows):
    with open(dst/n,'w')as h:
        w=csv.DictWriter(h,list(rows[0]));w.writeheader();w.writerows(rows)
ref=Path('inputs/ref')
ledger=[]; stats=[]; delta=[];late=[]
def compare(what,a,b,cols=None):
    assert a.keys()<=b.keys()
    for (t,l),r in a.items():
        z=b[t,l]
        for v in (cols or (r.keys()-{'t','R','w'})):
            eps=abs(r[v]-z[v])
            ledger.append(dict(source=what,t=t,label=l,key=v,expected=z[v],observed=r[v],absolute=eps,relative=eps/abs(z[v])if z[v]else '',tolerance=1e-9,passed=int(eps<=1.e-9)))
def val(q,t,k):
    A,B,P,M,I,J=[q[t,z][k]for z in ('135','357','+','-','+i','-i')]
    a=(A+B)/2;b=(P-M)/2;c=(I-J)/2
    assert max(abs((P+M)/2-a),abs((I+J)/2-a))<1e-10
    return np.array([a,b,c])
def assess(z,r,stage,t,kind):
    a,b,c=z
    d=math.hypot(b,c)
    return dict(R=r,stage=stage,time=t,obs=kind,offset=a,cos=b,sin=c,minimum=a-d,maximum=a+d,plus_i=a+c,minus_i=a-c,threshold_all=(abs(a)/d if d>0 else None),threshold_i=abs(a/c)if c!=0 else None)
for r in [11,13,15]:
    p=parse(dst/f't+{r}.csv');m=parse(dst/f't-{r}.csv')
    assert len(p)==len(m)==150
    compare(f'flow{r}',p,parse(ref/f'flow{r}.csv'))
    if r==11:compare('back11',m,parse(ref/'back11.csv'))
    for t in sorted(set(i[0]for i in p)):
        for k,s in [('J',-1),('n',1)]:
            x=val(p,t,k);y=val(m,-t,k)
            assert abs(y-s*x*np.array([1,1,-1])).max()<1e-10
            for sn,z in [(1,x),(-1,y)]:
                stats.append(assess(z,r,'Taylor',sn*t,k))
        for lab in ['+i','-i']:
            assert abs(p[t,lab]['H'])<1e-10
            assert abs(p[t,lab]['varH']-6.875)<1e-10
for r in [13,21,23,25,27,29]:
    f=f'high{r}w2.csv';source=parse(ref/f)
    if r<=25:
        label='rerun';q=parse(dst/f)
        assert set(q)==set(source)
        compare(f,q,source)
        if r==13:compare('high13 vs Taylor',q,parse(dst/'t+13.csv'),['norm','J','n','Jfl','nfl','ReC','ImC','Lint'])
    else:label='reference';q=source
    for t in sorted(set(i[0]for i in q)):
        for k in ['n','J']:late.append(assess(val(q,t,k),r,label,t,k))
    c=val(q,4.75,'n')-val(q,4.5,'n')
    delta.append(assess(c,r,label,'4.50 to 4.75','Delta N'))
save('comparison.csv',sorted(ledger,key=lambda d:(d['source'],d['t'],d['label'],d['key'])))
save('phase.csv',stats);save('late.csv',late);save('window.csv',delta)
assert all(a['passed']for a in ledger)
print('comparisons',len(ledger),'max absolute error',max(d['absolute']for d in ledger))
print('reference R=29',delta[-1])
print('new R=25',delta[-3])
