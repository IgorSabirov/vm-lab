"""After exploration, check combinatorial timing proof directly against labelled return times at origin."""
from model import r
import sys,csv,itertools
from collections import defaultdict,Counter
from pathlib import Path
base=Path(__file__).resolve().parents[1];root=Path(sys.argv[1]);summary=Counter()
with (root/'checks/gap.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow('case i j kind n K M_total T_pred T_observed status'.split())
    for block in ('enum','probes','sample','main128A','main1024A','r131'):
        seeds={a.split()[0]:tuple(map(int,a.split()[2])) for a in (base/'design'/f'{block}.txt').read_text().splitlines() if a.split()[1]=='A'}
        reader=csv.reader((root/'run'/block/'events.csv').open());next(reader)
        for idx,rows in itertools.groupby(reader,lambda a:a[0]):
            if idx not in seeds:continue
            z=seeds[idx];n=len(z)
            events=defaultdict(list)
            for _,s,t,i,j,d,k,p in rows:
                if s=='1':events[i,j].append((int(t),int(k),int(p)))
            x=r.named(z);m=0
            while r.nf(r.word(x)):
                m+=r.nf(r.word(x))
                x=r.forward(x)
            for (i,j),y in events.items():
                t,k,p=y[0]
                if t:continue
                if len(y)>1 and y[1][1]<0:
                    assert k<0 and y[1][0]==1
                    summary['local_M']+=1;continue
                width=1 if k>0 else 2
                branch='S' if k>0 else 'last_M'
                b=K=0
                for h in range(width,n):
                    a=z[(p+h)%n]
                    b+=a>>1
                    if a&1:K+=b
                pred=n+K-m
                obs=y[1][0] if len(y)>1 else ''
                status='OK' if pred==obs else 'censored' if obs=='' else 'bad'
                w.writerow([idx,i,j,branch,n,K,m,pred,obs,status]);summary[branch,status]+=1
                assert status!='bad',(idx,i,j,pred,obs)
print(summary)
