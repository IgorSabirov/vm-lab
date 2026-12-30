"""Exact time averages on previously scheduled, symbolically reproved tails."""
import itertools,csv,sys
from pathlib import Path
import induct as I,dense
from fractions import Fraction as F
from collections import Counter
I.setlaw("G")
dest=Path(sys.argv[1]); out=[]
def sample(st,p,s):
 n,x,c=st
 for i in range(p):
  for j in range(p,len(c)):
   if x[i]==x[j]:
    if not c[i]==c[j]==(2 if s>0 else 1):yield i,j
   elif c[i]==c[j]==(2 if s>0 else 1) and (x[i]-x[j])%n==1 and x[i] not in x[p:] and x[j] not in x[:p]:
    yield i,j
def measure(w,s,st,p,durs,linear,K):
 n,x,c=st; q=len(c)-p
 u=[[] for j in c];wt=[0,0];den=0;length=0
 for a,b in durs:
    n,x,c=st
    for i,j in sample(st,p,s):
        for h in [i,j]:u[h].append((den,c[h]))
    dt,st,_=I.tick(st,p,s)
    assert dt==a
    # A jump of multiple ticks entails only free moves until the endpoint.
    for ix,C in enumerate([c[:p],c[p:]]):wt[ix]+=C.count(3)*(b if linear else a)
    den+=b if linear else a
    length+=a
 assert den>0 and all(u)
 # In the time direction of increasing t, a pre-I maximum x=0 means
 # that colour 3 filled the gap preceding it. Reverse the order for s<0.
 event=[Counter(),Counter()];gap3=[0,0];endcode=[0,0]
 for j,a in enumerate(u):
    h=int(j>=p);event[h].update(k for t,k in a)
    span=0
    for z,(t,k) in enumerate(a):
        inv=(z-s)%len(a);d=s*(t-a[inv][0])
        if (s==1 and z==0) or (s<0 and z+1==len(a)):d+=den
        assert d>=0
        span+=d
        gap3[h]+=d*(k==1)
        endcode[h]+=int(k==1)
    assert span==den
 assert gap3==wt,(w,s,gap3,wt)
 assert all(d[1]==d[3] for d in event)
 assert len(set(len(u[i]) for i in range(p)))==len(set(len(u[i])for i in range(p,p+q)))==1
 a,b=[F(t,den)for t in wt]
 m=(p+a)/2;l=(q+b)/2
 assert sum(event[0].values())==sum(event[1].values())
 v=sum(event[0].values())
 out.append([w,s,p,q,int(linear),K,length,den,v,event[0][1],event[1][1],a,b,m,l,m-l,m/p,l/q,int(m==l),int(m/p==l/q)])
def run(w,s,targ,blocks,period):
 p,st=I.start(w,s)
 if period:
    first=st;du=[];t=0
    while t<int(period):
        dt,st,_=I.tick(st,p,s);t+=dt;du.append((dt,0))
    assert t==int(period) and first==st
    measure(w,s,st,p,du,False,'0')
 else:
    t=0
    while t<int(targ):
        dt,st,_=I.tick(st,p,s);t+=dt
    assert t==int(targ)
    first=st
    for j in range(int(blocks)):dt,st,_=I.tick(st,p,s)
    r=I.prove(first,st,int(blocks),p,s)
    measure(w,s,first,p,r["durations"],True,r["kappa"])
def main():
 for w,s,t,b,k in list(csv.reader(open('inputs/extra_schedule.csv')))[1:]:
    run(w,int(s),t,b,k)
 for w in ['3','33','2330','2303','23302330','906','906834']:
    for s in [1,-1]:
        r=I.find(w,s)
        measure(w,s,r['state'],r['p'],r['durations'],True,r['kappa'])
 with (dest/'tails.csv').open('w')as f:
    t=csv.writer(f,lineterminator='\n');t.writerow('word sign A B growing kappa duration0 time_weight events raw1A raw1B mean3A mean3B bitA bitB diff normalizedA normalizedB balance normalized'.split());t.writerows(out)
 print(len(out),Counter((r[4],r[2]==r[3],r[-2],r[-1])for r in out))
if __name__=='__main__':main()
