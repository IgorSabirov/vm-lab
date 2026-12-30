from certify import save
from check import parse,evolve,profile
from branch import U,V,W
from itertools import product
from math import comb,prod
from fractions import Fraction
from collections import Counter,defaultdict
import sys,csv

def make(z):return parse(''.join({'U':U,'V':V,'W':W}[i]for i in z))
def O(z):
 q=prod(v**v for j in (5,10)for v in Counter(x&j for x,a,b in z).values())
 return tuple(Fraction(prod(k**k for k in cnt.values()),q) for cnt in profile(z))

def check_mi():
 for m in range(1,11):
    tests={}
    for u in range(m+1):
       for w in range(m+1-u):
          v=m-u-w
          z=make('U'*u+'V'*v+'W'*w)
          a=O(z);p=(a[0],a[-1])
          assert p not in tests
          tests[p]=(u,w)
          for r,b in zip((u,w),p):
             assert b==Fraction(r**r,(m+r)**(m+r)*(5*m)**(5*m))
def cases():
 out=[]
 for x,y in [('UUVVV','UVUVV'),('WUVVV','WVUVV'),('UUVVW','UVUVW'),('UUVWV','UVUWV')]:
    for s in (1,-1):
      a,b=make(x),make(y);d={};witness=[]
      for t in range(56):
         if 'O' not in d and O(a)!=O(b):d['O']=t
         if len(a)!=len(b):d.setdefault('N',t)
         a,_,(t1,e1,h1)=evolve(a,s)
         b,_,(t2,e2,h2)=evolve(b,s)
         if e1!=e2 and 'E'not in d:
            d['E']=t;witness=sorted(set(e1)^set(e2))
         if t1!=t2:d.setdefault('T',t)
         if h1!=h2:d.setdefault('I',t)
      if s==-1 or 'W'not in x:assert not d
      out.append([x,y,s,*[d.get(k,'')for k in ['O','N','I','T','E']],*list(witness[0]if witness else ('',''))])
 save('examples','X Y sign O N I T E A B',out)
def direct(m):
 ws=list(map(''.join,product('UVW',repeat=m)));zs={w:make(w)for w in ws}
 groups=[ws];ans={}
 for t in range(180):
   after=[]
   for g in groups:
      if t>16 and 'W'not in g[0]:
          assert all('W'not in x for x in g)
          continue
      p=defaultdict(list)
      for w in g:
          zs[w],_,(_,e,_)=evolve(zs[w],1);p[tuple(e)].append(w)
      for matches in p.values():
          if len(matches)>1:after.append(matches)
          else:ans[matches[0]]=t
   groups=after
   if not groups:break
 return ans
def summarize(path):
 h=defaultdict(Counter);a=defaultdict(dict)
 for row in csv.DictReader(open(path)):
    m,k,t=map(int,(row['m'],row['num_W'],row['first_singleton_zero_based']))
    z=row['word'];assert z.count('W')==k and k>0 and len(z)==m and z not in a[m]
    h[m,k][t]+=1;a[m][z]=t
    assert 16<=t<2048
 for m in range(1,11):
    assert len(a[m])==3**m-2**m
    for k in range(1,m+1):assert sum(h[m,k].values())==comb(m,k)*2**(m-k)
    if m<=5:assert direct(m)==a[m]
 save('histogram','m countW t words',[(m,k,t,n)for (m,k),d in sorted(h.items())for t,n in sorted(d.items())])
 worst={m:max(a[m].values())for m in a}
 save('summary','m total singleton_Eplus blind_Eplus classes_Eplus classes_Eminus last_j example',[(m,3**m,len(a[m]),2**m,len(a[m])+1,1,max(a[m].values()),min(k for k,v in a[m].items()if v==worst[m]))for m in sorted(a)])
if __name__=='__main__':
 assert __debug__
 check_mi()
 cases()
 summarize(sys.argv[1])
