from inverse import *
from random import Random
import csv,sys
from pathlib import Path

def run(out):
    out.mkdir(parents=True,exist_ok=True)
    with (out/'examples.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow('word sign ticks domains checked survivors'.split())
        for word in ['7BC','B7C']:
            for which in ['+','-','+-']:
                for n in range(1,11):
                    obs={s:(n,generate(word,s,n)[0]) for s in signs(which)}
                    d,ws,k=solve(strip(word),obs)
                    assert word in ws
                    wr.writerow([word,which,n,''.join(map(str,d)),k,len(ws)])
                    if max(x.bit_count()for x in d)==1:break
    with (out/'diamonds.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow('word time1 A1 B1 time2 A2 B2 D'.split())
        for w in ('7BC','B7C'):
            evt=[(-t-1,x,y)for t,x,y in reversed(generate(w,-1,5)[0])]+list(generate(w,1,5)[0])
            for a,b,d in graph(evt)[1]:
                t,x,y=evt[a];u,i,j=evt[b]
                wr.writerow([w,t,x,y-3,u,i,j-3,d])
    with (out/'large.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow('N M seed sign ticks events forced unresolved replay'.split())
        for size,count in [(64,8),(256,4),(1024,2),(2048,1)]:
            for seed in range(906,906+count):
                rng=Random(seed)
                w=''.join(rng.choice('0123456789ABCDEF')for _ in range(size))
                geom=strip(w);m=len(hidden(w))
                logs={s:generate(w,s,64)[0] for s in (1,-1)}
                for which,n in [('+',32),('-',32),('+-',16),('+-',32),('+-',64)]:
                    obs={s:(n,tuple(e for e in logs[s] if e[0]<n)) for s in signs(which)}
                    d,ws,k=solve(geom,obs,limit=0)
                    assert all(mask>>(c-1)&1 for mask,c in zip(d,hidden(w)))
                    fixed=sum(v.bit_count()==1 for v in d)
                    if fixed==m:
                        result=pack(geom,[v.bit_length()for v in d])
                        assert result==w
                        assert all(generate(result,s,n)[0]==events for s,(n,events) in obs.items())
                    wr.writerow([size,m,seed,which,n,sum(len(log)for _,log in obs.values()),fixed,m-fixed,int(fixed==m)])
                    f.flush()
            print('tested',size,flush=True)
    with (out/'audit.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow('N words both_directions ticks events diamonds boundary'.split())
        for n in range(1,4):
            total=diam=bd=0
            for w in product('0123456789ABCDEF',repeat=n):
                word=''.join(w); obs={}
                for s in (1,-1):
                    u,v=validate(word,s,16)
                    total+=u;diam+=v;bd+=u-v
                    obs[s]=(16,generate(word,s,16)[0])
                    assert sum(1 for x in boundary(strip(word),s,obs[s][1]))==u-v
                d,_,_=solve(strip(word),obs,limit=0)
                assert all(mask>>(c-1)&1 for mask,c in zip(d,hidden(word)))
            wr.writerow([n,16**n,2*16**n,16,total,diam,bd])
            print('verified',n,flush=True)

def signs(which):
    return [s for s,c in [(1,'+'),(-1,'-')] if c in which]
if __name__=='__main__':
    assert __debug__
    run(Path(sys.argv[1]))
