from stats import *
from statistics import median
def summarise(P):
    rows=[];summary=[]
    for s,h in [('large',4),('largeH',2),('S1',2)]:
        a=read(P/'results'/('early_'+s+'.csv'))
        for k,t in group(a,('root','b','j','center')).items():
            assert len(t)==11 and t[-1]['registered']=='1'
            x=next(v for v in t if v['registered']=='1')
            rows.append(dict(h=h,root=k[0],b=k[1],j=k[2],center=k[3],first=int(x['t']),ctr=float(x['center_min']),d=float(x['group_min']),no_contact=int(all(float(y['group_min'])>2.30 for y in t)),sequence=''.join(y['registered'] for y in t)))
    out('first',rows)
    for h in [4,2]:
        for subset in ['new','all']:
            for i in range(0,61,6):
                v=[r for r in rows if r['h']==h and r['first']==i and (subset=='all' or r['b']!='0')]
                summary.append(dict(h=h,subset=subset,t=i,n=len(v),centers_far=sum(r['ctr']>2.3 for r in v),all_far=sum(r['d']>2.3 for r in v),never_close=sum(r['no_contact'] for r in v)))
    out('timing',summary)
if __name__=='__main__':summarise(Path(sys.argv[1]))
