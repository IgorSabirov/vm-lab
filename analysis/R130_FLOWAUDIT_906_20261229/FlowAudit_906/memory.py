"""Finite independent checks of a family of hidden colour choices, plus exact periodic aliasing."""
import sys,csv,gzip
from collections import Counter
from pathlib import Path
from itertools import product
from orientation import parse,step,events,digits
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'data'
def choose(bits):
 return ''.join(('1157B','1517B')[int(b)] for b in bits)
def mixed():
 with (out/'binary.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow(['d','tests','steps','common_length','common_J','same_coordinates','same_events','correct_color_difference'])
  for d in range(1,8):
   a0=parse(choose('0'*d));n=256;J=0
   xs=[parse(choose(b)) for b in product('01',repeat=d)]
   var=[set(5*i+j for i,b in enumerate(word)if b=='1'for j in [1,2])for word in product('01',repeat=d)]
   for _ in range(n):
    z,y=step(a0,1);et=events(z,1);J+=sum(v in ('merge_in','out','regular')for v in et.values())
    for i,x in enumerate(xs):
     t,xs[i]=step(x,1)
     assert len(x)==len(z) and events(t,1)==et
     diff=set()
     for (m,a,b),(M,A,B)in zip(x,z):
      assert (a,b)==(A,B) and not ((m^M)&10)
      if m!=M:diff.add(a)
     assert diff==var[i]
    a0=y
   o.writerow([d,len(xs),n,len(a0),J,True,True,True])
 for w in ('0011','0101'):
  z=parse(choose(w));L=[]
  for i in range(128):
   L.append(len(z));_,z=step(z,-1)
  if w=='0011':ref=L
  else:
   print('mixed backward, different lengths',[(i,u,v)for i,(u,v)in enumerate(zip(ref,L)) if u!=v][:4])
   with (out/'mixed.csv').open('w') as f:
    o=csv.writer(f,lineterminator='\n');o.writerow(['t','u_minus_0011','u_minus_0101']);o.writerows((i,*z) for i,z in enumerate(zip(ref,L)))
def alternating():
 base=Path(__file__).resolve().parent/'data'
 with gzip.open(base/'signs.csv.gz','rt')as f:signs={r['word']:r for r in csv.DictReader(f)if r['flips']=='12'}
 assert len(signs)==14
 with gzip.open(base/'series.csv.gz','rt')as f:periods={r['word']:int(r['period'])for r in csv.DictReader(f)if r['word']in signs}
 with (out/'alternating.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('word period J_per_cycle residue u_plus u_minus J_plus J_minus sign'.split())
  for w,r in signs.items():
   P=periods[w];assert P in (12,24);trace={}
   for s in (1,-1):
    y=parse(w);j=0
    for i in range(P):
     trace[s,i]=len(y),j
     z,y=step(y,s);j+=sum(v in ('merge_in','out','regular')for v in events(z,s).values())
    t=''.join(digits[m] for m,_,_ in y)
    assert len(t)==len(w)and t in w+w
    trace[s,P]=len(y),j
   assert trace[1,P]==trace[-1,P]and j>0
   for a in [64,128]:
    e=a%P;u,h=trace[1,e];v,k=trace[-1,e]
    # At time n*period+e sign = sign(slope*n+intercept), denominators positive.
    slope=(u-v)*j;intercept=(u-len(w))*k-(v-len(w))*h
    sg=int(r[str(a)])
    assert sg*slope>=0 and sg*(slope*(a//P)+intercept)>0 and (4*e)%P==e
    o.writerow([w,P,j,e,u,v,h,k,sg])
if __name__=='__main__':alternating();mixed()
