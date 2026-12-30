"""Additional checks. The tabulated 16-state update from blind/check.py is independent of the bits implementation."""
from measure import *
from random import Random
sys.path.insert(0,'blind')
import check
sys.path.insert(0,'inverse')
import inverse as inv
def entropy(C):
    # uniform over words, partition via exact keys
    return sum(len(g)*log2(len(g))for g in C)/sum(map(len,C))
def info(D):
 d={(w,s):tape(w,s,8,8)for w,s in product(pool,(1,-1))}
 rows=[]
 for k in ['O','E','M','N','T','ET','EO','EN']:
    for h in [0,1,2,3,4,8]:
       key=lambda w:paths(d,w,k,'±',h)
       g=partition(pool,key)
       rr=[entropy(g)]
       for f in [phi,rot]:
          finer=partition(pool,lambda w:(key(w),f(w)))
          rr.append(rr[0]-entropy(finer))
       rows.append([k,h,len(g)]+[f'{v:.10f}' for v in rr])
       if h==8:
          if k=='O':assert abs(rr[1]-1/3)<1e-9
          if k=='E':assert abs(rr[1]-1/6)<1e-9
          if k in ('EO','T','ET','EN'):assert rr[1]==rr[2]==0.
 # Post-selection decision trees. Only request extra bits within the remaining classes.
 bits=[]
 for k in ('E','ET','EO'):
    for g in partition(pool,lambda w:paths(d,w,k,'±',3)):
       if len(g)==1:continue
       vals=[]
       for w in g:
          a,b=verify.parse(w)[0]
          x,y=d[w,1][0][:2]
          assert (0,0)in x['E'] and (1,0)in y['E'] and (0,2)in y['E']
          u=next(int(c)//2 for i,j,c,v in y['ec']if i==0)
          code=str(a//2)+str(u)
          assert {'01':1,'11':2,'10':3}[code]==a
          if k=='E':
             v=next(int(e)//2 for i,j,c,e in y['ec']if j==0)
             code+=str(v if a==3 else b//2)
          vals.append(code);bits.append([k,' '.join(g),w,code])
       assert len(set(vals))==len(g)
 write(D,'bits3','channel group word conditional_code',bits)
 write(D,'entropy','channel h classes Hword Hphi Hrotation',rows)
def audit(D):
 rows=[];r=0;ts=0
 for n,seeds in [(64,8),(256,4),(1024,2),(2048,1)]:
    for seed in range(906,906+seeds):
      rng=Random(seed);w=''.join(rng.choice('0123456789ABCDEF') for _ in range(n))
      geom=inv.strip(w);p=sum(c in '13'for c in geom)
      obs={};data={}
      for s in [1,-1]:
        z=check.parse(w);events=[];trace=[]
        for t in range(64):
          z,y,(T,E,acts)=check.evolve(z,s);events.extend((t,i,j+p)for i,j in E)
          if t>=32:trace.append((z,E,T))
        obs[s]=(32,tuple(e for e in events if e[0]<32))
        data[s]=trace
      dom,ws,used=inv.solve(geom,obs,limit=0)
      assert used==0 and all(m in (1,2,4) for m in dom)
      w1=inv.pack(geom,[m.bit_length()for m in dom])
      assert w1==w
      for s in [1,-1]:
        z=dense.parse(w1);matches=events=0
        for t in range(64):
           y,z=dense.step(z,s)
           if t<32:continue
           target,E,T=data[s][t-32]
           assert target==z and E==[(a,b)for a,b,x,v in marks(y,s)]and tuple(T)==simultaneous(y)
           events+=len(E);matches+=1
        rows.append([n,seed,len(dom),s,len(obs[s][1]),matches,events]);r+=matches;ts+=events
 print('Forecast replays',r,ts)
 write(D,'continuation','N seed M sign input_E next_ticks next_E',rows)
def check729(D):
 rows=[]
 for s in [1,-1]:
    e=0
    for w in words:
       u=dense.parse(w);z=check.parse(w)
       for i in range(20):
          y,u=dense.step(u,s)
          z,p,(T,E,acts)=check.evolve(z,s)
          assert u==z and y==p and tuple(T)==simultaneous(y) and E==[(a,b)for a,b,x,v in marks(y,s)]
          e+=len(E)
    rows.append([s,len(words),20,len(words)*20,e])
 write(D,'control','sign inputs ticks transitions E',rows)
def totals(D):
 rows=[];sets=list(csv.DictReader(open(D/'sweep.csv')))
 late=list(csv.DictReader(open(D/'negative.csv')))
 assert len(late)==168
 for channel in dict.fromkeys(x['readout']for x in sets):
    g=[r for r in sets if r['readout']==channel]
    n,c,u,p=[sum(int(r[k])for r in g) for k in ('starts','classes','unique','uncertified_starts')]
    h=max(int(r['max_depth'])for r in g)
    assert n==1693692 and p==(6*len(late) if channel=='E-'else 0)
    rows.append([channel,n,c,u,n-u-p,p,h])
 write(D,'totals','channel starts classes unique periodic_ambiguous growing_ambiguous last',rows)
def witnesses(D):
 # Independent Python check of all support patterns producing the worst horizons in C++.
 rows=[];sweep=list(csv.DictReader(open(D/'sweep.csv')))
 for sample in sorted({r['witness']for r in sweep}):
    tests=[r for r in sweep if r['witness']==sample]
    maxh=max(int(r['max_depth'])for r in tests)
    cand=[inv.pack(inv.strip(sample),a+b)for a in permutations((1,2,3))for b in permutations((1,2,3))]
    data={(w,s):tape(w,s,maxh+2,0)[0]for w,s in product(cand,[1,-1])}
    for test in tests:
       k,h=test['readout'],int(test['max_depth'])
       def one(x):
          g=tuple((a,b)for a,b,c,d in x['ec']if '3'in(c,d))
          return {'E+':x['E'],'E-':x['E'],'Epm':x['E'],'Tpm':x['T'],'ETpm':x['ET'],'ENpm':(x['E'],x['N']),'Egpm':(x['E'],g),'ETgpm':(x['ET'],g)}[k]
       signs={'E+':[1],'E-':[-1]}.get(k,[1,-1])
       def count(t):return len(set(tuple(tuple(one(x)for x in data[w,s][:t])for s in signs)for w in cand))
       a,b,c=count(h-1),count(h),count(h+2)
       assert a<b==c
       rows.append([sample,k,h,a,b,c])
 write(D,'witnesses','pattern channel h classes_before classes_at classes_two_after',rows)
if __name__=='__main__':
 assert __debug__
 D=Path(sys.argv[1]);info(D);audit(D);check729(D);totals(D);witnesses(D)
