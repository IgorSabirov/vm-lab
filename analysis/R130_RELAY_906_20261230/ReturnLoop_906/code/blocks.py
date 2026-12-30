from pathlib import Path
import csv,sys,math,itertools
from fractions import Fraction as Q
from collections import Counter,defaultdict
import induct as I,dense
from aliases import cut,marks,weight,rot
I.setlaw('G')
def repro(w,s,targ,blocks,period):
 p,st=I.start(w,s)
 if period:
    first=st;du=[];t=0
    while t<int(period):
        dt,st,_=I.tick(st,p,s);t+=dt;du.append((dt,0))
    assert t==int(period) and first==st
    return dict(word=w,sign=s,p=p,state=first,durations=du,anchor=0,period_blocks=len(du),delta_L=0,duration0=t,duration_slope=0,kappa='0')
 else:
    t=0
    while t<int(targ):
        dt,st,_=I.tick(st,p,s);t+=dt
    assert t==int(targ)
    first=st
    for j in range(int(blocks)):dt,st,_=I.tick(st,p,s)
    return dict(word=w,sign=s,p=p,state=first,anchor=t,**I.prove(first,st,int(blocks),p,s))
def known():
 prior={(r['word'],int(r['sign'])):r for r in csv.DictReader(open('inputs/tails.csv'))}
 assert len(prior)==170
 for w,s,t,b,k in list(csv.reader(open('inputs/extra_schedule.csv')))[1:]:
    u=repro(w,int(s),t,b,k)
    assert u['kappa']==prior[w,int(s)]['kappa']
    yield u
 for w in ['3','33','2330','2303','23302330','906','906834']:
    for s in [1,-1]:
        u=I.find(w,s)
        assert u['kappa']==prior[w,s]['kappa']
        yield u
def counts(c):
 return tuple(c.count(i)for i in [1,2,3])
def R(c):
 a,b,d=c
 return min(a,b+d)
def J(c):return math.prod(i**i for i in c)
def swap(c):return c[1],c[0],c[2]
def stats(z):
 s,p,q=z['sign'],z['p'],len(z['state'][2])-z['p'];t=z['state']
 ar=Counter();br=Counter();h=Counter();l=Counter();g=z['delta_L'];e=0
 for a,b in z['durations']:
    n,x,c=t
    dt,t,_=I.tick(t,p,s);assert a==dt and b%2==0
    u,v=counts(c[:p]),counts(c[p:])
    for state,w,k in [((u,v),(a+1)//2,b//2),((swap(u),swap(v)),a//2,b//2)]:
        if w:ar[state]+=w
        if k:br[state]+=k
 assert sum(ar.values())==z['duration0'] and sum(br.values())==z['duration_slope']
 probs=br if g else ar
 def rd(pair):
    u,v=pair;return R(u),J(u),R(v),J(v)
 def sig(x):return set(rd(v) for v in x)
 def weight(a):return a[0]+a[2],a[1]+a[2]
 def full(a):return min(a[0]+a[2],a[1])>0 and min(a[1]+a[2],a[0])>0
 def sta(a):return len({(R(t[i]),J(t[i])) for t in a for i in [0]})==1
 def mul(t):return tuple(x for k in t for x in weight(k))
 def spread(U,F):return len({F(t) for t in U})
 def av(U,f):return Q(sum(f(t)*u for t,u in U.items()),sum(U.values()))
 state=next(iter(probs))
 nontrivial=all(min(rd1[0],rd1[2])>0 for rd1 in sig(probs))
 row=[z['word'],s,p,q,z['kappa'],len(ar),len(probs),len(sig(ar)),len(sig(probs)),int(nontrivial),spread(probs,lambda t:(R(t[0]),R(t[1]))),spread(probs,lambda t:(J(t[0]),J(t[1]))),av(probs,lambda t:len(set(mul(t)))==1),av(probs,lambda t:all(i==2 for i in mul(t))),av(probs,lambda t:mul(t)[0]-mul(t)[2]), Q(sum(i for i in probs.values())**2,sum(i*i for i in probs.values()))]
 return row,ar,br
HEAD='word sign p q kappa states support RJ supportRJ strictlypositive supportR supportJ mass_equal mass_2222 meanDiff participation'.split()
if __name__=='__main__':
 out=[];detail=[]
 for z in known():
    row,a,b=stats(z);out.append(row)
    for t in a:detail.append([row[0],row[1],*t[0],*t[1],a[t],b[t]])
 dest=Path(sys.argv[1])
 for name,head,x in [('stability',HEAD,out),('hist','word sign nA1 nA2 nA3 nB1 nB2 nB3 a b'.split(),detail)]:
    with open(dest/(name+'.csv'),'w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head);w.writerows(x)
 v=[r for r in out if r[4]!='0']
 print(len(v),Counter((r[7]==1,r[8]==1,r[9],r[10]==1,r[11]==1)for r in v))
 print([r for r in v if r[8]==1 and min(r[2:4])>1][:10])
