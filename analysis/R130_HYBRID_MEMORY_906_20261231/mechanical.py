"""Two directions from the same paired cut, W only versus W and R. No port selection fitted to results."""
from hybrid_memory import *
import collections, time, gzip
sys.path.insert(0,str(ROOT/'mechanics'))
import crystal
def run(s,rate,T):
    t0=time.monotonic()
    key=f'{s:+d}_{rate}'
    outputs=ROOT/'build'
    final=ROOT/'results'
    cases=list(rows(JW/'synch'/'witness_pair.csv'))
    assert len(cases)==9972
    group=[(a,b) for a,b in map(prepared,cases)]
    # Only an exactly common signed mechanical path is shared.
    result=collections.Counter()
    @lru_cache(maxsize=262144)
    def single(z,read):
        Z=z;path=();out=[]
        for i in range(T):
            z,path,(ops,E,on,exchange)=coupled(Z,s,path,rate,read,crystal.evolve)
            out.append((E,len(z),ops,on,exchange))
            Z=z
        return out
    def first(a,b,j):
        return next((i+1 for i,(x,y) in enumerate(zip(a,b)) if x[j]!=y[j]),0)
    def pair(a,b):return tuple(first(a,b,k) for k in range(5))
    with gzip.open(outputs/f'wr_{key}.csv.gz','wt',newline='') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow('id s rate off_E off_N off_I off_W off_exchange on_E on_N on_I on_W on_exchange base_first_exchange alt_first_exchange'.split())
        for n,(x,y) in enumerate(group,1):
            a=single(x,False);b=single(y,False)
            c=single(x,True);d=single(y,True)
            f0=pair(a,b);f1=pair(c,d)
            q=[next((k+1 for k,v in enumerate(r) if v[4]),0) for r in (c,d)]
            if s==-1:
                assert not f0[0] and f0[1]==f0[2]==int(cases[n-1]['first_I'])
            wr.writerow([n,s,rate,*f0,*f1,*q])
            result[('A1_diverged' if f0[3] else 'A1_equal',bool(f0[0]),bool(f1[0]),bool(f1[2]),bool(f1[4]))]+=1
            if n in (1,100) or n%2000==0:
                print(key,n,crystal.evolve.cache_info(),int(time.monotonic()-t0),flush=True)
    with open(final/f'wr_{key}.csv','w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('s rate ticks W_only_A1 flag_dE_W flag_dE_WR flag_dI_WR flag_exchange_WR cases'.split())
        for v,h in sorted(result.items()):writer.writerow([s,rate,T,v[0],*map(int,v[1:]),h])
    print(key,'done',int(time.monotonic()-t0),crystal.evolve.cache_info(),flush=True)
if __name__=='__main__':
    s,rate,T=map(int,sys.argv[1:]);assert s in (-1,1) and rate>0 and rate%8==0 and T>0
    run(s,rate,T)
