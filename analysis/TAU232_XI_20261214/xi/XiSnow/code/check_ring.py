"""Cycle-balance certificates and an independent particle transport."""
from itertools import product
from pathlib import Path
import sys,csv
D=Path(sys.argv[1])
def step(k,B,n):
    i,s,p=k
    if p==0:return i,(-s if B>>i&1 else s),1
    return (i+s)%n,s,0
def cycles(n,b):
    left=set(product(range(n),(1,-1),(0,1)));cs=[]
    while left:
        k=min(left);c=[]
        while k in left:left.remove(k);c.append(k);k=step(k,b,n)
        cs.append(c)
    return cs
def simulate(n,b):
    h={(i,s,p):s for i,s,p in product(range(n),(1,-1),(0,1))}
    events=[]
    for t in range(2*n+1):
        for i in range(n):
            if (b>>i)&1:continue
            # A free gate is triggered by two changes in the predicted outgoing channels
            if all(h[i,s,0]!=h[i,s,1] for s in (1,-1)) and h[i,1,0]+h[i,-1,0]==0:
                events.append(str(t)+':'+str(i));b|=1<<i
        if t!=2*n:h={step(k,b,n):v for k,v in h.items()}
    return ' '.join(events),''.join('+' if h[i,s,p]>0 else '-' for p,i,s in product((0,1),range(n),(1,-1)))
def admissible(parent,new):
    ix={a:i for i,c in enumerate(parent) for a in c}
    groups=[[] for _ in parent]
    for c in new:
        tags={ix[k] for k in c};assert len(tags)==1
        groups[tags.pop()].append(len(c))
    return all(any(sum(a*s for a,s in zip(z,sg))==0 for sg in product([-1,1],repeat=len(z))) for z in groups)
sigs={(int(r['n']),int(r['mask'])):sum(1<<int(i) for i in r['F'].split()) for r in csv.DictReader(open(D/'X2.csv'))}
with open(D/'Xcheck.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('n mask extensions admissible min_additions alternative_minimizers predicted_mask independent_mask error tolerance status'.split())
    total=0
    for n in range(3,10):
        cs={b:cycles(n,b) for b in range(1,1<<n)}
        for b,original in cs.items():
            assert all(sum(k[1] for k in c)==0 for c in original)
            ways=0;opts=[]
            for m,final in cs.items():
                if (b&m)!=b:continue
                ways+=1
                if admissible(original,final):opts.append(m^b)
            total+=ways
            z=min(map(int.bit_count,opts),default=-1)
            winners=[i for i in opts if i.bit_count()==z]
            assert len(winners)<=1
            best=winners[0] if winners else -1;pred=sigs.get((n,b),-1)
            assert pred==best and z==(-1 if best==-1 else b.bit_count())
            w.writerow([n,b,ways,len(opts),z,max(0,len(winners)-1),pred,best,0,0,'pass'])
    assert total==sum(3**n-2**n for n in range(3,10))
with open(D/'Xtransport.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('n mask events_analyzed events_independent state_analyzed state_independent error tolerance status'.split())
    for r in csv.DictReader(open(D/'X1.csv')):
        n,b=int(r['n']),int(r['mask'])
        seq,end=simulate(n,b)
        assert (r['events'],r['state_at_2n'])==(seq,end)
        w.writerow([n,b,r['events'],seq,r['state_at_2n'],end,0,0,'pass'])
print('extensions',total,'; all trajectories matched')
