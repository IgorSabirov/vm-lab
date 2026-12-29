"""Local history reversal and one-step event reciprocity. No constraints on p, q or colors for competing words."""
from covers import parse, step
from itertools import product
import csv,sys,collections
from pathlib import Path
digits="0123456789ABCDEF"
def stream(x,s,steps):
 r=[len(x)]
 for i in range(steps):
  _,x=step(x,s);r.append(len(x))
 return r
def events(y,s):
 tok={}
 for j,(m,a,b) in enumerate(y):
  t,an,bn=y[(j+1)%len(y)]
  if a is not None and b is not None:tok[a,b]=('hold' if m==(12 if s==1 else 3)else 'out' if m==(3 if s==1 else 12) else 'regular')
  if (m,t)==(1,2):tok[a,bn]='merge_out' if s==1 else 'merge_in'
  if (m,t)==(8,4):tok[an,b]='merge_in' if s==1 else 'merge_out'
 return tok
flip={'hold':'merge_out','out':'merge_in','merge_out':'hold','merge_in':'out','regular':'regular'}
def direction(w,rng,n=12):
 x=parse(w);trace=stream(x,-1,rng)[:0:-1]+stream(x,1,rng)
 return trace
def canonical(v):return min(v[i:]+v[:i]for i in range(len(v)))
def main(out):
 stats=collections.Counter();catalog=collections.defaultdict(list)
 for n in range(1,5):
  for seq in product(digits,repeat=n):
   w=''.join(seq);x=parse(w);y,z=step(x,1);iv,b=step(z,-1)
   a1,a2=events(y,1),events(iv,-1)
   assert {k:flip[v]for k,v in a1.items()}==a2 and any(x==b[i:]+b[:i]for i in range(n))
   stats['words']+=1;stats.update(a1.values())
   if n<=3:catalog[n].append((w,direction(w,10)))
 with open(out/'step.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['action','count']);wr.writerows(sorted(stats.items()))
 with open(out/'orientation.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['word','from','to','center','middle_length','trace','direct_candidates','reverse_candidates'])
  for w in ['C','03','0123','0312','3','906','0132','0231']:
   t=direction(w,32);cand=[]
   for size in range(2,12):
    for i in range(0,len(t)+1-size):
     seq=t[i:i+size];n=min(seq)
     if n>=4:continue
     k=seq.index(n)
     if max(k,size-1-k)>10:continue
     fwd=sum(z[10-k:10-k+size]==seq for _,z in catalog[n])
     bwd=sum(z[11+k-size:11+k]==seq[::-1]for _,z in catalog[n])
     assert fwd
     if not bwd:cand.append((max(abs(i-32),abs(i+size-1-32)),i,i+k,n,seq,fwd,bwd))
    if cand:break
   if cand:
    _,i,k,n,seq,fwd,bwd=min(cand)
    wr.writerow([w,i-32,i+len(seq)-33,k-32,n,' '.join(map(str,seq)),fwd,bwd])
   else:wr.writerow([w,'','','','','none within search','',''])
 x=parse('C');y=x;words=[]
 for t in range(6):
    words.append(''.join(digits[m]for m,a,b in y));y=step(y,1)[1]
 assert x==y
 print('periodic orbit',words,stats)
if __name__=='__main__':main(Path(sys.argv[1]))
