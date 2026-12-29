"""Recover all colours using only contact times and first incident marked passes on the + ray."""
import sys,csv,collections
from itertools import product
from pathlib import Path
from covers import step,parse
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'data'
def colour(m,port):return ((m>>port)&1)+2*((m>>(2+port))&1)
def recover(t,mask,port,T):
 # T = set of ticks with a co-location of this carrier. No initial colours or sizes.
 c=2 if mask=='84'else colour(int(mask,16),port)
 for j in range(t,0,-1):
  c=((0,3,1,2)if j in T else (0,2,1,3))[c]
 return c
def test(w):
 z=parse(w)
 orig={(port,label):colour(m,port)for m,a,b in z for port,label in enumerate((a,b)) if label!=None}
 assert {port for port,i in orig}=={0,1}
 T=collections.defaultdict(set);res={};sample=0;hidden=0
 for t in range(512):
  y,z=step(z,1)
  for j,(m,a,b)in enumerate(y):
   n,aa,bb=y[(j+1)%len(y)]
   if a!=None and b!=None:
    T[0,a].add(t);T[1,b].add(t)
    if m==12:continue
    key=(a,b);mask=format(m,'X')
   elif (m,n)==(8,4):
    key=(aa,b);mask='84'
   else:continue
   if any(x not in res for x in enumerate(key)):
    sample+=1;hidden+=mask=='84'
    for x in enumerate(key):
     if x not in res:res[x]=recover(t,mask,x[0],T[x])
  if len(res)==len(orig):break
 assert res==orig and sample<=len(orig)
 return sample,hidden,t
if __name__=='__main__':
 with (out/'repair.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('length n_words masks_read hidden_included last_tick_max'.split())
  for n in range(1,5):
   cases=[test(''.join(format(v,'X')for v in w))for w in product(range(16),repeat=n)if any(m&5 for m in w)and any(m&10 for m in w)]
   a,b,c=zip(*cases);r=[n,len(a),sum(a),sum(b),max(c)];print(r);o.writerow(r)
  for w in ('109414','109444','1157B','1517B','906'):print(w,test(w))
