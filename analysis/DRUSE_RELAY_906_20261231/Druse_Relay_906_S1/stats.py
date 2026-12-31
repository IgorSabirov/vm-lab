"""Report outputs under results/. Inputs from contact directory supplied as the argument."""
from pathlib import Path
import csv,hashlib,sys,itertools,collections
import numpy as np
def read(p):
    with open(p) as f:return list(csv.DictReader(f))
def digest(q):return hashlib.sha256(q.tobytes()).hexdigest()
def out(n,a):
    with open(Path('results')/(n+'.csv'),'w') as f:
        w=csv.DictWriter(f,fieldnames=list(a[0]));w.writeheader();w.writerows(a)
def group(t,fields=('root','b','j')):
    d=collections.defaultdict(list)
    for r in t:d[tuple(r[k] for k in fields)].append(r)
    return d
def names(r):return set(map(int,r['pids'].split()))
def join(s):return ' '.join(map(str,sorted(s)))
def compute(c):
    base=c/'results'
    ins=group(read(base/'input_S1.csv'))
    data={}
    for s,count,h in [('large',128,4),('largeH',32,2),('S1',96,2)]:
        tab,five,lab,fix=[group(read(base/(n+s+'.csv'))) for n in ['','five_','lab_','fixed_']]
        assert len(tab)==len(five)==len(lab)==count
        for (t,b,j),v in sorted(tab.items()):
            k=(t,b,j)
            assert [r['phase'] for r in v]==['pre','cut','r1','r2','r3','r4','final']
            a=five[k][0];l=lab[k][0];F=fix[k];m=ins[k][0]
            assert len(F)==int(a['plane']) and {int(r['center']) for r in F}==names(a)
            y=v[-1]
            assert float(y['dt'])==h*.001 and y['anyD']==l['allD']
            with np.load(c/'state'/s/('_'.join(k)+'.npz')) as f:
                x=f['x'];p=f['F'];th=f['th']
                assert digest(x[0])==m['x'] and digest(th[0])==m['h'+str(h)]
                assert len(x[0])==int(m['seed'])+1450 and np.array_equal(x[-1,int(m['seed']):],p[0])
                assert p.shape==(6,1450,3) and np.isfinite(p).all() and len(th)==250
                for r,z in zip(v,[x[-1],*p]):
                    assert r['hash']==digest(z) and len(names(r))==int(r['Y']) and max(names(r),default=0)<1450
                    assert (int(r['Y'])>=3)==bool(int(r['event']))
                assert np.all(f['post'][:,1]==1.)
            same=set.intersection(*(names(r) for r in v))
            keep={int(r['center']) for r in F if int(r['fixed'])}
            joint=keep&same
            assert sum(int(r['alsoY'])*int(r['fixed']) for r in F)==len(joint)
            positive=j in ('0','3')
            d=dict(root=t,b=b,j=j,h=h,matched=int(positive),Y=int(y['Y']),event=int(y['event']),connected=int(int(y['links'])>=3),anyD=int(y['anyD']),
                Y8=int(y['Y8']),Y16=int(y['Y16']),minus=int(y['offsetM']),plus=int(y['offsetP']),lab=int(l['initial_event']),orthogonal=int(l['lateral_event']),
                precut=int(v[0]['event']),cut=int(v[1]['event']),every=int(all(int(r['event']) for r in v)),
                same3=int(len(same)>=3),five=int(a['event']),plane=int(a['plane']),direct=int(a['same']),opposite=int(a['opposite']),
                joint_end=int(len(names(a)&names(y))>=3),fixed19=int(len(keep)>=3),joint19=int(len(joint)>=3),
                drift=float(y['drift']),rms=float(y['rms']),final_ids=join(names(y)),same_ids=join(same),cb_ids=join(names(a)),fixed_ids=join(keep),joint_ids=join(joint))
            data[t,int(b),int(j),h]=d
    assert len(data)==256
    return data
def analyze(d):
    roots=sorted({k[0] for k in d})
    out('branches',[d[k] for k in sorted(d)])
    metrics=list(next(iter(d.values())));metrics=metrics[metrics.index('Y'):metrics.index('drift')]
    totals=[];blocks=[];summary=[];byroot=[];pairs=[];transitions=[]
    for t,b,j in itertools.product(roots,range(4),range(4)):
        x,y=[d[t,b,j,h] for h in [4,2]]
        p=dict(root=t,b=b,j=j,matched=x['matched'])
        for name in ['event','Y','five','plane','direct','opposite','same3','fixed19','joint19','lab']:
            p[name+'4']=x[name];p[name+'2']=y[name]
        for name in ('final_ids','same_ids','cb_ids','fixed_ids','joint_ids'):
            p[name]=join(set(map(int,x[name].split()))&set(map(int,y[name].split())))
        pairs.append(p)
    out('paired',pairs)
    rng=np.random.default_rng(906001)
    for section,B in [('new',[1,2,3]),('all',[0,1,2,3]),('prior',[0])]:
        pick=rng.integers(len(B),size=(20000,8,len(B)))
        z=np.arange(8)[None,:,None]
        for metric in metrics:
            array=np.array([[[[d[t,b,j,h][metric] for j in range(4)] for b in B] for t in roots]for h in [4,2]])
            est=(array[:,:,:,0]+array[:,:,:,3]-array[:,:,:,1]-array[:,:,:,2])/2
            for h,val in zip([4,2,'change'],[est[0],est[1],est[1]-est[0]]):
                low,high=np.percentile(val[z,pick].mean((1,2)),[2.5,97.5])
                summary.append(dict(subset=section,metric=metric,h=h,delta=val.mean(),lo=low,hi=high,pos=(val>0).sum(),tie=(val==0).sum(),neg=(val<0).sum()))
                if h=='change':continue
                q=array[0 if h==4 else 1]
                a,b1,b2,c=q.sum((0,1))
                totals.append(dict(subset=section,metric=metric,h=h,narm=16*len(B),j0=a,j1=b1,j2=b2,j3=c,matched=a+c,one=b1+b2))
                for i,t in enumerate(roots):
                    byroot.append(dict(subset=section,metric=metric,h=h,root=t,matched=q[i][:,[0,3]].sum(),one=q[i][:,[1,2]].sum(),delta=val[i].mean()))
                if section=='all':
                    for i,t in enumerate(roots):
                        for m,b in enumerate(B):
                            blocks.append(dict(root=t,b=b,metric=metric,h=h,j0=q[i,m,0],j1=q[i,m,1],j2=q[i,m,2],j3=q[i,m,3],delta=val[i,m]))
            if metric in ['event','same3','five','joint_end','fixed19','joint19','lab']:
                for arm,idx in [('matched',[0,3]),('one',[1,2])]:
                    v=array[:,:,:,idx]
                    counts=np.bincount((v[0]*2+v[1]).ravel(),minlength=4)
                    transitions.append(dict(subset=section,metric=metric,arm=arm,neither=counts[0],only2=counts[1],only4=counts[2],both=counts[3]))
    for name,L in [('totals',totals),('intervals',summary),('byroot',byroot),('blocks',blocks),('transitions',transitions)]:out(name,L)
    for r in totals:
        if r['subset']!='prior' and r['metric'] in ['event','Y','five','same3','joint19','fixed19','lab']:print(*r.values())
if __name__=='__main__':
    Path('results').mkdir(exist_ok=True)
    analyze(compute(Path(sys.argv[1])))
