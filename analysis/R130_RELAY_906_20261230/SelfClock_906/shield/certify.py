"""Algebraic checks of single-leaf clocks and finite-context tests in the forward direction."""
from blind import tick,affine,start,U,V,State,F
from branch import W
from itertools import product
from collections import Counter,defaultdict
from fractions import Fraction
from pathlib import Path
import csv

def save(k,header,rows):
 with open(k+'.csv','w')as f:
    o=csv.writer(f,lineterminator='\n');o.writerow(header.split());o.writerows(rows)
def assert_all(s,ww,anchor,r,g,a,b):
 states=[start(w,s)for w in ww]
 t=F(0);clock=[]
 def advance(states,t,phase):
    out=[];evset=[]
    for z in states:
       dt,v,ev=tick(z,s);out.append(v);evset.append((z.n,z.x,z.c[:2]+z.c[3:],dt,ev))
    assert all(w==evset[0]for w in evset)
    i,e,op,j=ev
    if len(ww)>1:
       assert j!=2 and (i==2)==(e==2)
       if z.x[2]==1 or z.x[2]==z.n-1:assert i in (1,3)
       if e==2:
          hit=tuple(q.c[2]for q in states)
          assert len(set(hit))==len(ww)
          if s<0:assert z.c[-1]==3
          if phase!='search':clock.append((s,phase,t,*hit,z.c[-1]))
    return out,t+dt
 while t<anchor:states,t=advance(states,t,'prefix')
 assert t==anchor
 orig=states
 for i in range(r):states,t=advance(states,t,'search')
 symbolic=list(map(affine,orig,states))
 def next_k(q):return F(q.a+q.b,q.b)
 expected=[State(next_k(z.n),tuple(map(next_k,z.x)),z.c) for z in symbolic]
 assert all(z.n.b==g for z in symbolic)
 t=F(0)
 for i in range(r):symbolic,t=advance(symbolic,t,'block')
 assert expected==symbolic and t==F(a,b)
 print('Affine',s,ww,anchor,r,'kappa',Fraction(g*g,b))
 return clock
def cl():
 plus=assert_all(1,[U,V],23,24,4,26,8)
 minus=assert_all(-1,[U,V,W],26,33,4,39,12)
 assert_all(1,[W],900,1440,200,9524,14400)
 assert len(plus)==5 and len(minus)==6
 for n,(_,phase,t,u,v,b)in enumerate(plus):
    if phase=='prefix':assert t==n*n+5*n+1
    else:
      assert t==F(n*n+5*n+1-23,4*n+10-22)
    assert (u,v,b)==((2,1,3)if n%2==0 else(2,3,1))
 for n,(_,phase,t,u,v,w,b)in enumerate(minus):
    k,i=divmod(n,3)
    if phase=='prefix':assert t==5+9*i
    else:
      assert t==F(6+(23+4*i)+5+9*i-26,2+4*i)
    assert (u,v,w,b)==[(1,3,2,3),(3,2,1,3),(2,1,3,3)][i]
 save('phase','sign portion j U V W B',[(s,p,t,u,v,'',b)for s,p,t,u,v,b in plus]+minus)
def local():
 d=defaultdict(dict)
 for row in csv.DictReader(open('branch.csv')):
    t=int(row['j']);k=row['letters']
    d[t][k]=tuple(row[f] for f in ('T','E','mask'))
 def at(t,letters):
    z=d[t];return z[letters[:len(next(iter(z)))]]
 equiv={};rows={}
 for v in map(''.join,product('UVW',repeat=4)):
    a=[at(t,v)for t in range(28)]
    for t in range(16):
       assert equiv.setdefault(t,a[t][1])==a[t][1]
    for t in range(16,26):
       assert equiv.setdefault((t,tuple(x=='W' for x in v)),a[t][1])==a[t][1]
    assert a[1][2]=={'U':'E','V':'B','W':'F'}[v[0]]
    assert a[7][2]=={'U':'6','V':'7','W':'3'}[v[1]]
    assert a[15][2]=={'U':'E','V':'B','W':'F'}[v[2]]
    assert [i for i,w in enumerate(a)if w[1]=='13']==[16+int(v[2]=='W')]
    q=int(v[2]=='W'); t=25+q
    assert a[t][0]=='17'
    assert a[t][2]==[{'U':'6','V':'7','W':'3'},{'U':'D','V':'C','W':'9'}][q][v[3]]
    e=t+int(q and v[3]=='V')
    assert [i for i,w in enumerate(a)if w[1]=='17']==[e]
    rows[v[2:]]=(t,a[t][2],e,a[e][2])
 save('decision','predecessor leaf T4 mask_at_T4 E4 mask_at_E4',[(r[0],r[1],*d)for r,d in rows.items()])
if __name__=='__main__':
 assert __debug__
 cl();local()
