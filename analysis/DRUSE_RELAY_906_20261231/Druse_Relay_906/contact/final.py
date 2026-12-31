"""Tabulate robustness without collapsing four rotations into independent samples."""
import sys,csv,collections
from pathlib import Path
from statistics import mean
def load(n):
    with open('results/'+n+'.csv') as f:return list(csv.DictReader(f))
def write(n,rows):
    with open('results/'+n+'.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def group(t,*cols):
    d=collections.defaultdict(list)
    for r in t:d[tuple(r[c] for c in cols)].append(r)
    return d
def summary(s):
    w=group(load(s),'root','b','j')
    observations=[]
    for k,v in w.items():
        assert len(v)==7
        assert tuple(r['phase']for r in v)==('pre','cut','r1','r2','r3','r4','final')
        fixed=set.intersection(*[set(r['pids'].split()) for r in v])
        r=v[-1]
        observations.append(dict(series=s,root=k[0],b=k[1],j=k[2],Y=int(r['Y']),event=int(r['event']),allscans=int(all(int(r['event'])for r in v)),same3=int(len(fixed)>=3),nsame=len(fixed),stable=' '.join(sorted(fixed,key=int))))
    write('persistent_'+s,observations)
    return observations
def analyze(s,sub):
    records=[]
    for root,Y in list(group(sub,'root').items())+[(('all',),sub)]:
        sets=[sorted([r for r in Y if int(r['j'])==j],key=lambda r:(r['root'],int(r['b'])))for j in range(4)]
        q=len(sets[0])
        assert all(len(v)==q for v in sets)
        for c in ['event','Y','allscans','same3']:
            a,b,z,d=[sum(r[c]for r in u)for u in sets]
            records.append(dict(series=s,root=root[0],metric=c,n=q,j0=a,j1=b,j2=z,j3=d,same=a+d,one=b+z,diff=(a+d-b-z)/(2*q)))
    return records
if __name__=='__main__':
    totals=[]
    for s in ['base','large','largeH']:
        if not Path('results/'+s+'.csv').exists():continue
        t=summary(s);totals+=analyze(s,t)
        if s=='large':
            x=[r for r in t if r['b']=='0'];totals+=analyze('matched',x)
        if s=='largeH':
            assert len(t)==len(x)==32
            for a,b in zip(x,t):assert (a['root'],a['j'],a['b'])==(b['root'],b['j'],b['b'])
            write('paired_steps',[dict(root=a['root'],j=a['j'],Y4=a['Y'],Y2=b['Y'],event4=a['event'],event2=b['event']) for a,b in zip(x,t)])
    write('summary',totals)
    for r in totals:
        if r['root']=='all':print(*r.values())
